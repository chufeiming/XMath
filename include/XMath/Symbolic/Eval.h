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
 *      `XmRational_ToDouble`（**D-13 单一实现点原则**：05 篇 §4.4、26 篇 §3.6 C4）
 *      ⇒ 本层**不自研**第二份「有理数 → double」。
 *
 *      **R2b f64 路径的误差界由「契约」推导**：该转换的契约是相对误差上界
 *      `|v − q| / |q| ≤ 2^-51`（真值 q、结果 v）⇒ 推出 `|v − q| ≤ |v| · 2^-50`
 *      ⇒ 本入口给 `err.abs = |v| · 2^-50`、`err.rel = 2^-50`（真值为零时取 0）。
 *      **可判定性分两档（03 篇 §3.1 强制）**：**真值为零 ⇒ `XM_CERT_EXACT`**；
 *      **真值非零 ⇒ `XM_CERT_BOUNDED`**。⚠ 不得**用转换后的 double 再算一遍
 *      误差来「验证」这个界（那是自我确认，零判据力）。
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
 *          ② f64 求值成功 ⇒ cert == XM_CERT_EXACT（真值为零）或 XM_CERT_BOUNDED
 *              （真值非零），且误差界满足 03 篇 §3.1；
 *          ③ 恒定拒绝入口**不读**入参、**不写**出参（e == NULL 亦安全）；
 *          ④ 失败路径不改写任何出参（22 篇 §3.1）
 *  线程:   reentrant（无共享可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-23  rev1  初版（R7-WE：L2 符号代数对接层落地 —— 求值与判定通道）
 *      2026-10-23  rev2  **f64 入口解除恒定拒绝**（R7-WE f64 波次）：L0-Arith 的
 *                         `XmRational_ToDouble` 已交卷验收 ⇒ 本入口接上转换，
 *                         误差界由契约推导，cert = XM_CERT_BOUNDED（**签名零变更**）
 *      2026-10-24  rev3  **零值分支的 cert 订正**（28 篇 D-72 ③/④ 的上游订正，
 *                         负责人裁定）：真值为零 ⇒ `cert = XM_CERT_EXACT`（**签名
 *                         零变更**，只改档位判定与本文档）；真值非零 ⇒ 仍为
 *                         `XM_CERT_BOUNDED`。**依据**：03 篇 §3.1「两者皆 0 表示
 *                         精确」「**上界为 0 的充要条件是『可判定为精确』**」+
 *                         `XmRational_ToDouble` 的契约「`v == 0` ⇒ `*out == 0.0`
 *                         （正零）」⇒ 零值时转换**零误差** ⇒ 可判定为精确。
 *      2026-10-24  rev4  **引用订正**：「（02 篇 §4.1 单一实现点）」**引错** ——
 *                         02 篇 §4.1 是「**跨路权的固定接口**」；「单一实现点
 *                         原则」是 **D-13**（05 篇 §7.3 纪律 15、26 篇 §3.6 C4）
 *                         ⇒ 改为引 D-13（**原句保留在本记录里，不静默改写**）
 *      2026-10-24  rev5  **引用订正（第二次，V-7 复核）**：rev4 记录的出处
 *                         「（05 篇 §7.3 纪律 15、26 篇 §3.6 C4）」**引错** ——
 *                         05 篇 §7.3 是「**契约偏离登记**」（四条偏离，与单一实现
 *                         点无关）；「单一实现点原则」的原文在 **05 篇 §4.4**
 *                         （该节「纪律 15」的第 ① 条，见
 *                         `05_L1数论多项式与有限域设计.md:399-400`）⇒ **改为引
 *                         05 篇 §4.4**（**26 篇 §3.6 C4 那一半不动**）；本盒式头
 *                         R2 正文的出处同步改为「（**D-13 单一实现点原则**：05 篇
 *                         §4.4、26 篇 §3.6 C4）」。**rev4 的原句逐字保留在本
 *                         记录里，不静默改写**。
 *      2026-10-25  rev6  **补登记取 `[EVOLVING]` 的理由与冻结条件**（W-N4f；
 *                       23 篇 §3 五件套第 2 件「稳定级」）：本头 4 条 `[EVOLVING]`
 *                       声明（1 个类型 + 3 个函数）的 `@note` 各写明
 *                       ① 当前为何不能冻结（覆盖面 / 上游转换契约 / 通道尚未落地
 *                       等**具体的不确定对象**）② 冻结条件（可判定的事件 + 一次
 *                       ABI 基线重生成后保持不变）⇒ **只改注释 ⇒ 公共 API 签名
 *                       与 ABI 零漂移**。另：`XmVarBinding` 的相邻注释块由**行注释**
 *                       改为**块注释**（取级理由必须落在**可解析的 `@note` 段**）。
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

/**
 * @brief 变量绑定（求值上下文的一项）。[EVOLVING]
 * @note 名字与值都由**调用方拥有**：本层只在调用期间读取，不复制、不释放。
 * @note **稳定级取 `[EVOLVING]` 的理由**（23 篇 §3 五件套第 2 件「稳定级」）：
 *       ① **当前为何不能冻结**——本结构目前只是**冻结接口里的占位**（本版不做
 *       变量替换，`binds` 形参只校验形状）⇒ 真正落地时它要回答的问题尚未定稿：
 *       名字匹配规则、绑定值的值域、要不要作用域 ⇒ 变的是字段**语义**（不是字段
 *       个数）；
 *       ② **冻结条件**——变量替换语义定稿（名字匹配规则 **且** 值域 **且**
 *       作用域口径）**且** 本结构的字段集合在一次 ABI 基线重生成后保持不变 ⇒
 *       随**负责人统一重生成 ABI 基线**（06 篇 §2.2「冻结说明」第 2 条）再改标
 *       `[STABLE]`。
 */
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
 * @note **稳定级取 `[EVOLVING]` 的理由**（23 篇 §3 五件套第 2 件「稳定级」）：
 *       ① **当前为何不能冻结**——本入口的**覆盖面**（只覆盖「无变量 + 有理常量
 *       + 整次幂」的常量子式）会随 L2 的能力扩展而变：一旦纳入变量绑定或命名
 *       函数，`XM_BAD_PARAM` 与 `XM_UNSUPPORTED` 的分界就会移动 ⇒ 失败码清单与
 *       成功语义都未定稿；
 *       ② **冻结条件**——「常量子式」的判定口径与 `XM_UNSUPPORTED` 的触发条件
 *       定稿 **且** 本入口的失败码清单在一次 ABI 基线重生成后保持不变 ⇒ 随
 *       **负责人统一重生成 ABI 基线**（06 篇 §2.2「冻结说明」第 2 条）再改标
 *       `[STABLE]`。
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
 * @param[out] cert  可判定性（真值为零 ⇒ XM_CERT_EXACT；真值非零 ⇒
 *                   XM_CERT_BOUNDED；失败时不写）。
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
 * @note **转换走 L0-Arith 的公共入口** `XmRational_ToDouble`（**D-13 单一实现点
 *       原则**）⇒ 本层**不自研**第二份「有理数 → double」。
 * @note **误差界由契约推导**（不是观测反推）：该转换的契约给
 *       `|v − q| / |q| ≤ 2^-51`（真值 q、结果 v）⇒ 推出 `|v − q| ≤ |v| · 2^-50`
 *       ⇒ 本入口给 `err.abs = |v| · 2^-50`、`err.rel = 2^-50`（真值为零时取 0）。
 * @note **可判定性分两档**（03 篇 §3.1）：**真值为零 ⇒ `XM_CERT_EXACT`** ——
 *       本路径的值是**精确有理数**，而 `XmRational_ToDouble` 的契约明写
 *       「`v == 0` ⇒ `*out == 0.0`（**正零**）」（`XMath/Arith/Rational.h`
 *       的「可判定的契约」）⇒ **转换零误差** ⇒ 真值恰为 0 时 f64 结果**就是**
 *       真值本身 ⇒ **可判定为精确**；且 03 篇 §3.1 的组合语义「有效上界 =
 *       max(abs, rel × |value|)」在零值时给出有效上界 0 ⇒「**上界为 0 的充要
 *       条件是『可判定为精确』**」**强制**这一档（不能用「把 rel 取非零」规避）。
 *       **真值非零 ⇒ `XM_CERT_BOUNDED`**：**不是** `XM_CERT_EXACT`（f64 结果
 *       不精确）、**不是** `XM_CERT_UNVERIFIED`（本路径的误差界**可证**）。
 * @note **本版不做变量替换**：常量子式的定义是「不含任何变量节点」⇒ 含变量的
 *       表达式一律 `XM_BAD_PARAM`；`binds` 形参只校验其形状，不参与求值。
 * @note **稳定级取 `[EVOLVING]` 的理由**（23 篇 §3 五件套第 2 件「稳定级」）：
 *       ① **当前为何不能冻结**——本入口的**误差界口径**不是自证的，而是**从
 *       L0 的转换契约推导**（`|v − q| / |q| ≤ 2^-51` ⇒ `|v − q| ≤ |v| · 2^-50`，
 *       03 篇 §3.1），而 `XmRational_ToDouble` 的契约本身仍在演进；可判定性还
 *       分两档（真值为零 ⇒ `XM_CERT_EXACT`，真值非零 ⇒ `XM_CERT_BOUNDED`）
 *       ⇒ 上游契约一动，本入口的误差界与 `cert` 档位就跟着变；
 *       ② **冻结条件**——L0「有理数 → double」的契约与 03 篇 §3.1 的可判定性
 *       分档口径定稿 **且** 本入口的失败码清单在一次 ABI 基线重生成后保持不变
 *       ⇒ 随**负责人统一重生成 ABI 基线**（06 篇 §2.2「冻结说明」第 2 条）改标
 *       `[STABLE]`。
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
 * @note **稳定级取 `[EVOLVING]` 的理由**（23 篇 §3 五件套第 2 件「稳定级」）：
 *       ① **当前为何不能冻结**——本入口目前是**恒定拒绝的预留通道**（依赖
 *       `XM_HAVE_FLINT` 下编入的 FLINT `ca`，本机构型未编入 ⇒ 恒返回
 *       `XM_UNSUPPORTED` 且恒不写出参）⇒ 通道真正落地时它的语义才第一次被
 *       定义（是否读 `binds`、`cert` 的取值、`XM_CERT_EXACT` 的回灌口径）
 *       ⇒ 现阶段的签名与失败码**都只是占位**；
 *       ② **冻结条件**——可判定号通道在 `XM_HAVE_FLINT=ON` 构型下**实际落地**
 *       （06 篇 §4.5）**且** 本入口的入参集合与失败码清单在一次 ABI 基线重生成
 *       后保持不变 ⇒ 随**负责人统一重生成 ABI 基线**（06 篇 §2.2「冻结说明」
 *       第 2 条）再改标 `[STABLE]`。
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
