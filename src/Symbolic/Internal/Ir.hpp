/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Ir.hpp
 *  模块:   symbolic（L2 符号代数对接层） / internal（私有 IR 的布局与助手）
 *  职责:   不可变引用计数树的节点布局、扁平化构造助手与节点不变量
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 节点是纯数据（无构造函数）**：公共头把 `XmSymExpr` 声明为不透明
 *      句柄，实现侧必须自己分配内存。本仓禁裸 `new`，而 placement new 被门禁
 *      L004 明文判红 ⇒ 只能走 `XmMem_Alloc` + **手工初始化成员**（与 L9 的
 *      图、稀疏层的矩阵同一口径）。
 *
 *      **R2 引用计数是原子的、节点是不可变的**：引用计数位在 POD 节点里 ⇒ 用
 *      `std::atomic_ref` 原子访问它（C++20；与 L9 的 confined 守卫同款手法），
 *      既不需要把节点变成非 POD，也不需要静态全局哨兵。节点的**内容**一旦
 *      构造完成即不再改写 ⇒ 子树共享零成本且安全。
 *
 *      **R3 释放路径是迭代的**：节点深度由用户决定（`Pow` / `Func` 可任意嵌套）
 *      ⇒ 递归释放可能爆栈 ⇒ 用节点自带的 `workNext` 串成**显式工作栈**，不
 *      分配额外内存、不递归。
 *
 *      **R4 句柄即根节点**：公共句柄 `XmSymExpr` 就是根节点的指针（节点自带
 *      引用计数）⇒ 子树共享只需在父节点里各持一份引用，调用方释放自己的句柄
 *      不影响父树。
 *
 *      **R5 诊断计数器（**仅供诊断**，不参与任何业务判定）**：本头暴露两个
 *      「活对象计数」查询（`XmI_NodeLiveCount` / `XmI_LiveBigIntCount`）。理由
 *      是一条**量具**理由：引用计数失衡（父节点多持一份、或创建者多留一份）
 *      在**普通构建**下是**隐形**的 —— 树照常可用、结果照常正确，只有消毒器
 *      档才看得见 ⇒ 必须有一条**普通构建就能红**的判据，否则这类缺陷只能
 *      靠 ASan 档兜底。两个计数器都是**纯诊断**：它们只观察、不改变任何
 *      语义；节点被**真正释放**（`XmMem_Free` 那一支）时计数 −1 ⇒ 「解析 N
 *      个表达式并全部释放 ⇒ 计数回到基线」这条断言即可把失衡变成红灯。
 *------------------------------------------------------------------------------
 *  依赖:   core/status、core/mem、arith/rational、symbolic/expr
 *  导出:   xm::sym（内部 C++ 面；不承诺 ABI）：节点助手 + 精确求值助手 +
 *          两个**诊断**计数器查询
 *  不变量: ① 节点内容不可变；② refcnt == 0 的节点必被释放；
 *          ③ 父节点持有每个孩子的一份引用（构造时 +1、释放时 −1）；
 *          ④ 失败路径不产出半成品节点；
 *          ⑤ 活节点计数 == 尚未被真正释放的节点数（诊断口径）
 *  线程:   reentrant（节点不可变；引用计数为原子操作；诊断计数器为原子量）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-23  rev1  初版（R7-WE：L2 符号代数对接层落地 —— 私有 IR）
 *      2026-10-23  rev2  增补 `XmI_EvalExact`（精确求值助手由文件私有**升格**为
 *                         共享助手：精确入口与 f64 入口共用 ⇒ 覆盖边界不分叉；
 *                         01 篇 §7 第 2 条）
 *      2026-10-24  rev3  增补两个**诊断**计数器查询（`XmI_NodeLiveCount` /
 *                         `XmI_LiveBigIntCount`）：引用计数失衡与早退路径漏释放
 *                         在普通构建下**隐形** ⇒ 补一条不依赖消毒器的判据
 *                         （R5）
 *============================================================================*/
#ifndef XMATH_SYMBOLIC_INTERNAL_IR_H
#define XMATH_SYMBOLIC_INTERNAL_IR_H

#include "XMath/Arith/Rational.h"
#include "XMath/Core/Mem.h"
#include "XMath/Core/Status.h"
#include "XMath/Symbolic/Expr.h"

#include <atomic>
#include <cstddef>
#include <cstdint>

namespace xm::sym {

/// IR 节点种类（7 种；06 篇 §2.1）
enum class XmSymKind : uint8_t {
    Const = 0, ///< 常量（持有精确有理数）
    Var   = 1, ///< 变量（名字）
    Add   = 2, ///< n 元加法（扁平的孩子数组）
    Mul   = 3, ///< n 元乘法（扁平的孩子数组）
    Pow   = 4, ///< 幂（孩子 0 是底数；`value` 是指数）
    Func  = 5, ///< 命名函数（`funcId` + 固定元数的孩子）
    Call  = 6  ///< 通用调用（`name` + 任意元数的孩子）
};

} /* namespace xm::sym */

/**
 * @brief 表达式节点（**纯数据**：无构造函数、无析构函数）。[INTERNAL]
 * @note 公共头把 `XmSymExpr` 声明为不透明指针，本结构是它的补全体；
 *       经 `XmMem_Alloc` 申请后**手工初始化**每个成员（禁 placement new）。
 * @note **必须位于全局作用域**：公共头已用 `typedef struct XmSymExprOpaque*`
 *       声明过该名字，若放进命名空间就会出现两个同名但无关的实体 ⇒ 引用处歧义。
 */
struct XmSymExprOpaque {
    xm::sym::XmSymKind kind;     ///< 节点种类（枚举在 xm::sym 内 ⇒ 此处须限定）
    int32_t           funcId;     ///< Func 的函数标识（其余节点为 -1）
    uint32_t          refcnt;     ///< 引用计数（经 `std::atomic_ref` 原子访问）
    uint32_t          childCount; ///< 孩子数
    XmRational        value;      ///< Const 的常量值 / Pow 的指数（**拥有**；其余为空）
    XmSymExprOpaque** children;   ///< 孩子数组（**拥有**；Add/Mul/Func/Call 非空）
    char*             name;       ///< Var / Call 的名字（**拥有**；其余为空）
    XmSymExprOpaque*  workNext;   ///< 释放路径的显式工作栈链（内部工作区）
};

namespace xm::sym {

/// 申请一个空节点（成员逐个初始化；refcnt 置 1）
XmStatus XmI_NodeAlloc(XmSymKind kind, XmSymExprOpaque** out);

/// 设置常量值 / 幂的指数（**复制**一份有理数；失败不改动节点）
XmStatus XmI_NodeSetValue(XmSymExprOpaque* node, const XmRational value);

/// 设置名字（复制一份；名字须是合法标识符）
XmStatus XmI_NodeSetName(XmSymExprOpaque* node, const char* name);

/// 接管孩子数组（各孩子 +1；失败时不接管任何孩子）
XmStatus XmI_NodeAdoptChildren(XmSymExprOpaque* node, const XmSymExpr* kids, int32_t n);

/// 增加引用计数
void XmI_NodeRetain(XmSymExprOpaque* node);

/// 减少引用计数；归零时**迭代**释放整棵子树（不递归）
void XmI_NodeRelease(XmSymExprOpaque* node);

/**
 * @brief 活节点计数（**仅供诊断**）。[INTERNAL]
 * @return uint64_t 当前**尚未被真正释放**的 IR 节点数。
 * @note 诊断口径：节点在 `XmI_NodeAlloc` 成功时 +1，在 `XmI_NodeRelease` 里
 *       走到 `XmMem_Free` 那一支（**真正释放**）时 −1。
 * @note **用途**：引用计数失衡（父节点多持一份、或创建者 adopt 之后多留一份）
 *       在普通构建下是**隐形**的 ⇒ 「解析 N 个表达式并全部释放后本计数回到
 *       基线」这条断言能在**普通构建**下把失衡变成红灯。
 * @warning **纯诊断**：本计数不参与任何业务判定，也不改变节点语义。
 * @see XmI_NodeAlloc(), XmI_NodeRelease()
 */
uint64_t XmI_NodeLiveCount(void);

/**
 * @brief L2 内部持有的 `XmBigInt` 句柄数（**仅供诊断**）。[INTERNAL]
 * @return uint64_t 当前被 L2 内部代码持有的 `XmBigInt` 句柄数。
 * @note 诊断口径：句柄进入 L2 的持有期时 +1、释放时 −1（成对出现在同一处）。
 * @note **用途**：早退路径漏释放 `XmRational_NumDen` 产出的句柄时，本计数
 *       不归零 ⇒ 普通构建下即可抓到这类泄漏。
 * @warning **纯诊断**：本计数不参与任何业务判定。
 * @see XmI_NodeLiveCount()
 */
uint64_t XmI_LiveBigIntCount(void);

/// 结构哈希（不可变性判据用；同一棵树恒得同一值）
uint32_t XmI_NodeHash(const XmSymExprOpaque* node);

/// 结构相等（种类 + 常量的精确值 + 名字 + 孩子序列逐位相同）
int32_t XmI_StructuralEqual(const XmSymExprOpaque* a, const XmSymExprOpaque* b);

/// 树深（叶子为 1）
uint32_t XmI_NodeDepth(const XmSymExprOpaque* node);

/// 孩子数
uint32_t XmI_NodeChildCount(const XmSymExprOpaque* node);

/// 精确有理求值（递归；产出一个**新建**的有理数句柄，调用方负责释放）
/// @note 覆盖边界 = 常量子式（无自由变量）+ 有理常量 + 整次幂：
///       含变量 ⇒ XM_BAD_PARAM；非整次幂 / 命名函数 / 通用调用 ⇒ XM_UNSUPPORTED；
///       `0^负整数` ⇒ XM_DOMAIN；指数幅值上限 1024（超限 ⇒ XM_UNSUPPORTED）。
/// @note **由两个求值入口共用**（精确入口与 f64 入口）⇒ 覆盖边界**不得分叉**。
XmStatus XmI_EvalExact(const XmSymExprOpaque* node, XmRational* out);

/// 名字是否是合法标识符（ASCII 字母 / 数字 / 下划线，首字符非数字）
bool XmI_IsValidIdent(const char* name);

/// 命名函数的元数（非法函数号返回 -1）
int32_t XmI_FuncArity(int32_t func_id);

/// 命名函数的名字（仅供诊断；非法函数号返回空串）
const char* XmI_FuncName(int32_t func_id);

} /* namespace xm::sym */

#endif /* XMATH_SYMBOLIC_INTERNAL_IR_H */
