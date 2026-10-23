/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   IR.h
 *  模块:   symbolic（L2 符号代数对接层） / ir（交换格式 XSX）
 *  职责:   XSX 交换格式的序列化与反序列化入口（跨进程 / 跨语言的唯一通道）
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 XSX 是本层唯一的跨边界交换通道**：进程内链接外部符号后端的形态
 *      不能跨进程、不能跨语言（06 篇 §4.2）⇒ 交换必须有**自己的**格式；外部
 *      后端的文本输出随其版本漂移 ⇒ 不能拿来做稳定承诺。
 *
 *      **R2 语法（v1）**：`(xsx 1 <expr> [<binds>])`。头部首元素必须是
 *      `(xsx <主版本> ...)`；主版本 ≠ 1 ⇒ `XM_BAD_PARAM`（**不得**猜测兼容）。
 *      空白（空格 / 换行 / 缩进）**不承载语义**。节点种类：`(const 分子/分母)`、
 *      `(var 名字)`、`(add <e> ...)`、`(mul <e> ...)`、`(pow <底数> (const 指数))`、
 *      `(func <函数号> <e> ...)`、`(call <名字> <e> ...)`。
 *
 *      **R3 常量恒以有理数形式书写**：`(const 1/3)`，分母为 1 时也写 `n/1`；
 *      **不出现**十进制浮点字面量（06 篇 §6 锚点 18）。导出文本里的常量必须
 *      逐字写成 `分子/分母`（锚点 3）。
 *
 *      **R4 XSX 不保证规范化**：两个语义等价的表达式可能有不同的文本 ⇒ 消费
 *      者**不得**用文本比较判定表达式相等（用 `XmSym_StructuralEqual`）。
 *
 *      **R5 导入器校验但不保留 binds 段**：绑定是**求值上下文**，不属于表达式
 *      本身，而公共导入入口没有绑定的出参 ⇒ 本版解析并校验 binds 段（畸形即
 *      `XM_BAD_PARAM`），但**不保留**其中的值 ⇒ 导入后再导出的文本**不含**
 *      binds 段。
 *------------------------------------------------------------------------------
 *  依赖:   core/status、symbolic/expr
 *  导出:   XmSym_ExportXsx、XmSym_ImportXsx
 *  不变量: ① 导出文本的常量恒为 `分子/分母` 形式（分母恒 > 0）；
 *          ② 导出**不写**结尾的 '\0'（调用方自行补）；③ 导入失败**不产生**
 *          半成品表达式（出参保持不变）
 *  线程:   reentrant（无共享可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-23  rev1  初版（R7-WE：L2 符号代数对接层落地 —— XSX 交换格式）
 *============================================================================*/
#ifndef XMATH_SYMBOLIC_IR_H
#define XMATH_SYMBOLIC_IR_H

#include "XMath/Core/Status.h"
#include "XMath/Symbolic/Expr.h"

#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/**
 * @brief 导出表达式的 XSX 文本（**两段式**）。[EVOLVING]
 * @param[in]  e   待导出的表达式句柄。
 * @param[out] buf 目标缓冲；容量查询时（cap == 0）可传 NULL。
 * @param[in]  cap 缓冲容量（字节）。
 * @param[out] len 实际写入的字符数（不含结尾 '\0'；失败时不写，XM_OVERFLOW 时
 *                  写需求数）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM e 或 len 为空；cap > 0 而 buf 为空。
 * @retval XM_OVERFLOW  容量不足（此时 *len 写入**需求长度**）。
 * @retval XM_UNSUPPORTED 常量的十进制文本超出本层的固定缓冲能力（能力边界，
 *                        04 篇 §4.3 纪律 6；本构型下不可达）。
 * @note 文本形如 `(xsx 1 (add (mul (var x) (const 1/3)) (pow (var x) (const 2/1))))`。
 * @note 两段式用法：先以 `cap = 0` 查询需求长度，再以足够容量填充；本函数
 *       **不写**结尾的 '\0'，调用方自行写 `buf[len] = '\0'`。
 * @warning 除 XM_OVERFLOW 外的一切失败路径**不写** `len` 与 `buf`（22 篇 §3.1）。
 * @see XmSym_ImportXsx()
 */
XmStatus XmSym_ExportXsx(const XmSymExpr e, char* buf, size_t cap, size_t* len);

/**
 * @brief 导入 XSX 文本（**单调用**，输入长度已知）。[EVOLVING]
 * @param[in]  text 待解析的文本（UTF-8 字节序列）。
 * @param[in]  len  文本长度（字节）。
 * @param[out] out  **新建**的表达式句柄（调用方负责释放；失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM text 或 out 为空；括号不配对；未知节点种类；非法有理数
 *                    写法（分母 ≤ 0、缺分母、十进制字面量）；非法变量名；
 *                    `add` / `mul` 的孩子数不足 2；`pow` 的指数不是常量节点；
 *                    `func` 的函数号越界或元数不符；主版本 ≠ 1。
 * @retval XM_OOM       节点、孩子数组或名字副本分配失败。
 * @note 空白不承载语义：解析器容忍任意空白、换行与缩进。
 * @note **不产生半成品**：任一环节失败 ⇒ 已建节点全部释放、`out` 保持调用方
 *       原值不变（22 篇 §3.1）。
 * @note 本版**校验但不保留** binds 段（见盒式头 R5）。
 * @see XmSym_ExportXsx()
 */
XmStatus XmSym_ImportXsx(const char* text, size_t len, XmSymExpr* out);

#ifdef __cplusplus
} /* extern "C" */
#endif

#endif /* XMATH_SYMBOLIC_IR_H */
