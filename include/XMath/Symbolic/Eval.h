/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Eval.h
 *  模块:   symbolic（L2 符号代数对接层） / eval（求值与可判定号通道）
 *  职责:   表达式求值（精确有理 + f64 入口）与可判定号通道的公共面
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 精确求值只覆盖常量子式**：本版 `XmSym_EvaluateRational` 只对「无自
 *      由变量、只含有理常量与整次幂」的子式给出**精确有理数**，可判定性恒为
 *      `XM_CERT_EXACT`（06 篇 §6 锚点 5）。含变量 ⇒ `XM_BAD_PARAM`；非整次幂
 *      ⇒ `XM_UNSUPPORTED`（结果一般是无理数，本层不表示无理数 ⇒ **不做近似
 *      降级**）；命名函数节点 ⇒ `XM_UNSUPPORTED`（能力缺失）。
 *
 *      **R2 f64 求值与精确入口共用同一份实现**：f64 路径 = 「精确有理求值」+
 *      「一次转换」⇒ 覆盖边界与 `XmSym_EvaluateRational` **完全一致**（不让两个
 *      入口的语义分叉）。转换**必须**走 L0-Arith 的公共入口
 *      `XmRational_ToDouble`（02 篇 §4.1 单一实现点）⇒ 本层**不自研**第二份
 *      「有理数 → double」。
 *
 *      **R2b f64 路径的误差界由「契约」推导**：该转换的契约是相对误差上界
 *      `|v − q| / |q| ≤ 2^-51`（真值 q、结果 v）⇒ 推出 `|v − q| ≤ |v| · 2^-50`
 *      ⇒ 本入口给 `err.abs = |v| · 2^-50`、`err.rel = 2^-50`（真值为零时取 0），
 *      可判定性恒为 `XM_CERT_BOUNDED`（**不是** `XM_CERT_EXACT`，**不是**
 *      `XM_CERT_UNVERIFIED`）。⚠ **不得**用转换后的 double 再算一遍误差来「验证」
 *      这个界（那是自我确认，零判据力）。
 *
 *      **R3 可判定号通道在 FLINT 缺席时恒定拒绝**：`XmSym_ExactEquality` 依赖
 *      FLINT `ca` 的精确实数模型（06 篇 §4.5）⇒ 后端未编入时返回
 *      `XM_UNSUPPORTED` 且**恒不写**出参，**不得**用「大概相等」或
 *      `XM_CERT_UNVERIFIED` 冒充（06 篇 §6 锚点 13、锚点 14）。
 *
 *      **R4 精确算术入口不带误差界出参**（03 篇 §8 范式 1）：精确有理数的结果
 *      误差恒为 0，带上界是伪信息 ⇒ `XmSym_EvaluateRational` 只有 `cert`。
 *------------------------------------------------------------------------------
 *  依赖:   core/status、core/precision、arith/rational、symbolic/expr
 *  导出:   XmVarBinding、XmSym_EvaluateRational、XmSym_Evaluate、XmSym_ExactEquality
 *  不变量: ① 精确求值成功 ⇒ cert == XM_CERT_EXACT 且结果是既约分数；
 *          ② f64 求值成功 ⇒ cert == XM_CERT_BOUNDED 且误差界满足 03 篇 §3.1；
 *          ③ 恒定拒绝入口**不读**入参、**不写**出参（e == NULL 亦安全）；
 *          ④ 失败路径不改写任何出参（22 篇 §3.1）
 *  线程:   reentrant（无共享可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-23  rev1  初版（R7-WE：L2 符号代数对接层落地 —— 求值与判定通道）
 *      2026-10-23  rev2  **f64 入口解除恒定拒绝**（R7-WE f64 波次）：L0-Arith 的
 *                         `XmRational_ToDouble` 已交卷验收 ⇒ 本入口接上转换，
 *                         误差界由契约推导，cert = XM_CERT_BOUNDED（**签名零变更**）
 *============================================================================*/
#ifndef XMATH_SYMBOLIC_EVAL_H
#define XMATH_SYMBOLIC_EVAL_H

#include "XMath/Arith/Rational.h"
#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"
#include "XMath/Symbolic/Expr.h"

#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/// 变量绑定（求值上下文的一项）[EVOLVING]
/// @note 名字与值都由**调用方拥有**：本层只在调用期间读取，不复制、不释放。
typedef struct XmVarBinding {
    const char* name;  ///< 变量名（ASCII 标识符）
    XmRational  value; ///< 绑定值（精确有理数）
} XmVarBinding;

/**
 * @brief 精确有理求值（**只覆盖常量子式**）。[EVOLVING]
 * @param[in]  e     待求值的表达式句柄。
 * @param[in]  binds 绑定数组（**调用方拥有**；本版**不**用它做变量替换，见下）。
 * @param[in]  nbind 绑定个数（不得为负；大于 0 时 binds 不得为空）。
 * @param[out] out   **新建**的精确有理数句柄（调用方负责释放；失败时不写）。
 * @param[out] cert  可判定性（成功时恒为 XM_CERT_EXACT；失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM e、out 或 cert 为空；nbind < 0；nbind > 0 而 binds 为空；
 *                    表达式含**变量节点**（不是常量子式）。
 * @retval XM_UNSUPPORTED 表达式含**非整次幂**（结果一般是无理数，本层不表示
 *                        无理数 ⇒ 不做近似降级）或含**命名函数节点**（能力缺失）。
 * @retval XM_DOMAIN      负整数次幂的底数为零（值域外）。
 * @retval XM_OOM         结果或中间量分配失败。
 * @note **本版不做变量替换**：常量子式的定义是「不含任何变量节点」⇒ 含变量的
 *       表达式一律 `XM_BAD_PARAM`；`binds` 形参是冻结接口的一部分，本版只校验
 *       其形状（nbind 与 binds 的一致性），不参与求值。
 * @note 精确算术入口**不带** `XmErrBound`（03 篇 §8 范式 1）：结果的误差恒为 0。
 * @see XmSym_Evaluate()
 */
XmStatus XmSym_EvaluateRational(const XmSymExpr e, const XmVarBinding* binds, int32_t nbind,
                                 XmRational* out, XmCert* cert);

/**
 * @brief f64 求值（**精确有理 → f64**：覆盖边界与精确入口完全一致）。[EVOLVING]
 * @param[in]  e     待求值的表达式句柄。
 * @param[in]  binds 绑定数组（**调用方拥有**；本版**不**用它做变量替换，见下）。
 * @param[in]  nbind 绑定个数（不得为负；大于 0 时 binds 不得为空）。
 * @param[out] value f64 结果（失败时不写）。
 * @param[out] err   误差界（失败时不写）。
 * @param[out] cert  可判定性（成功时恒为 XM_CERT_BOUNDED；失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM e / value / err / cert 为空；nbind < 0；nbind > 0 而 binds
 *                    为空；表达式含**变量节点**（不是常量子式）。
 * @retval XM_UNSUPPORTED 表达式含**非整次幂**（结果一般是无理数，本层不表示
 *                        无理数 ⇒ 不做近似降级）或含**命名函数 / 通用调用**节点
 *                        （能力缺失）；或指数幅值超出本层上限（1024）。
 * @retval XM_DOMAIN      负整数次幂的底数为零（值域外）；或精确值超出 double
 *                        可表示范围（**由 `XmRational_ToDouble` 的失败码原样传播**）。
 * @note **覆盖边界与 `XmSym_EvaluateRational` 完全一致**（两个入口共用同一份精确
 *       求值实现）⇒ 仅**常量子式**（无自由变量）+ 有理常量 + **整次幂**可求值。
 * @note **转换走 L0-Arith 的公共入口** `XmRational_ToDouble`（02 篇 §4.1 单一
 *       实现点）⇒ 本层**不自研**第二份「有理数 → double」。
 * @note **误差界由契约推导**（不是观测反推）：该转换的契约给
 *       `|v − q| / |q| ≤ 2^-51`（真值 q、结果 v）⇒ 推出 `|v − q| ≤ |v| · 2^-50`
 *       ⇒ 本入口给 `err.abs = |v| · 2^-50`、`err.rel = 2^-50`（真值为零时取 0）。
 * @note `cert == XM_CERT_BOUNDED`：**不是** `XM_CERT_EXACT`（f64 结果不精确），
 *       **不是** `XM_CERT_UNVERIFIED`（本路径的误差界**可证**）。
 * @note **本版不做变量替换**：常量子式的定义是「不含任何变量节点」⇒ 含变量的
 *       表达式一律 `XM_BAD_PARAM`；`binds` 形参只校验其形状，不参与求值。
 * @warning 失败时**不写** `value` / `err` / `cert` 三个出参（22 篇 §3.1）：调用方
 *          传入的哨兵值在返回后**逐字节不变**。
 * @see XmSym_EvaluateRational()
 */
XmStatus XmSym_Evaluate(const XmSymExpr e, const XmVarBinding* binds, int32_t nbind,
                        double* value, XmErrBound* err, XmCert* cert);

/**
 * @brief 可判定号通道：判定表达式是否等于某个精确有理数。[EVOLVING]
 * @param[in]  e      待判定的表达式句柄（**本版不读**）。
 * @param[in]  binds  绑定数组（**本版不读**）。
 * @param[in]  nbind  绑定个数（**本版不读**）。
 * @param[in]  target 目标有理数（**本版不读**）。
 * @param[out] isEqual 判定结果：1（相等）或 0（不等）（**本版恒不写**）。
 * @param[out] cert    可判定性（**本版恒不写**）。
 * @return XmStatus **恒返回 XM_UNSUPPORTED**。
 * @note **为什么是恒定拒绝**：该通道依赖 FLINT `ca` 的精确实数模型（06 篇
 *       §4.5），本机构型**未编入** FLINT ⇒ 通道不存在。
 * @warning **恒不写** `isEqual` / `cert`（22 篇 §3.1）；**不读**任何入参
 *          （`e == NULL` 亦安全）。
 * @warning 该通道**不得**用「大概相等」或 `XM_CERT_UNVERIFIED` 冒充可判定结论
 *          （06 篇 §6 锚点 13）。
 * @see XmSym_BridgeQuery()
 */
XmStatus XmSym_ExactEquality(const XmSymExpr e, const XmVarBinding* binds, int32_t nbind,
                              const XmRational target, int32_t* isEqual, XmCert* cert);

#ifdef __cplusplus
} /* extern "C" */
#endif

#endif /* XMATH_SYMBOLIC_EVAL_H */
