/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Expr.h
 *  模块:   symbolic（L2 符号代数对接层） / expr（表达式值类型与构造入口）
 *  职责:   XmSymExpr 不透明句柄、命名函数标识与表达式的构造入口
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 表达式是不可变引用计数树**：节点一经构造即不可改（06 篇 §2.1）；
 *      父节点持有孩子（孩子计数 +1）⇒ 同一子树可被多处共享而**零拷贝**，
 *      调用方释放自己的句柄不影响父树。构造入口**不折叠**常量（折叠只发生在
 *      求值期）⇒ n 元加法保留 n 个孩子、树深与项数脱钩（06 篇 §6 锚点 1）。
 *
 *      **R2 常量节点持有精确有理数而不是 double**：符号表达式的常量部分常常
 *      是 1/3、2/7 这样的有理数；若在 IR 层就丢成浮点，精度在**进入数值求值
 *      之前**已被永久污染且不可恢复（06 篇 §2.1「精确系数」条）。
 *
 *      **R3 本层不做符号化简**：构造器只搭树、不折叠、不重写（06 篇 §6 锚点 25
 *      的硬门禁）。「x + x」在本层就是两个孩子的加法节点，化简由外部后端负责。
 *
 *      **R4 公共面零外部后端命中**：本头全文不出现任何外部符号后端库名
 *      （06 篇 §6 锚点 23）⇒ 公共 ABI 与外部后端解耦。
 *------------------------------------------------------------------------------
 *  依赖:   core/status、arith/rational
 *  导出:   XmSymExpr、XmSymFuncId、XmSym_Release、XmSym_Const、XmSym_Var、
 *          XmSym_Add、XmSym_Mul、XmSym_Pow、XmSym_Func、XmSym_StructuralEqual
 *  不变量: ① 节点不可变：任何构造入口都不改写已有子树；
 *          ② 构造器产出的树深度 ≤ 2（n 元扁平化：Add/Mul 的孩子是入参本身）；
 *          ③ 常量节点持有的有理数恒约分且分母恒正（04 篇 §2.1）；
 *          ④ 失败路径不改写任何出参（22 篇 §3.1）
 *  线程:   reentrant（节点不可变；引用计数为原子操作，句柄本身不作跨线程共享）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-23  rev1  初版（R7-WE：L2 符号代数对接层落地 —— 表达式值类型）
 *      2026-10-24  rev2  **阴性结论登记**（26 篇 A-144 的反向判据 `--bidir` 命中
 *                      本文件 2 条 ⇒ 逐条判读**判为静态可达性过近似 ⇒ 不补**）：
 *                      `XmSym_Const` / `XmSym_Pow` 的 `XM_UNSUPPORTED` 来自 L1 的
 *                      有理数复制路径（`XmRational_Copy` → 大整数副本分配的长度
 *                      上限分支），而 L1 的有理数句柄**恒为单字幅值** ⇒ 该分支
 *                      不可达（60 个有理数样本实测零命中）⇒ ⇒ **公共面不承诺**该
 *                      码（补登记就是扩大承诺面 —— 28 篇 D-81 反向风险 ①）⇒
 *                      **公共 API 签名与 ABI 零漂移**（只改注释）。
 *============================================================================*/
#ifndef XMATH_SYMBOLIC_EXPR_H
#define XMATH_SYMBOLIC_EXPR_H

#include "XMath/Arith/Rational.h"
#include "XMath/Core/Status.h"

#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/// 表达式句柄（**布局私有**，只经 `XmSym_*` 接口访问）[EVOLVING]
/// @note 语义：不可变引用计数树的根节点；树节点有 7 种（06 篇 §2.1）：
///       常量 / 变量 / n 元加 / n 元乘 / 幂 / 命名函数 / 通用调用。
/// @note 本句柄的**布局不承诺稳定**（06 篇 §4.3：私有 IR 完全不承诺稳定）。
typedef struct XmSymExprOpaque* XmSymExpr;

/// 命名函数的标识（**本版只登记元数**，求值路径不支持，06 篇 §4.1）[EVOLVING]
/// @note 本枚举的每个成员都是**一元**函数（参数个数固定为 1）。
typedef enum XmSymFuncId {
    XM_SYM_FUNC_SIN   = 0,  ///< 正弦 sin(x)
    XM_SYM_FUNC_COS   = 1,  ///< 余弦 cos(x)
    XM_SYM_FUNC_TAN   = 2,  ///< 正切 tan(x)
    XM_SYM_FUNC_ASIN  = 3,  ///< 反正弦 asin(x)
    XM_SYM_FUNC_ACOS  = 4,  ///< 反余弦 acos(x)
    XM_SYM_FUNC_ATAN  = 5,  ///< 反正切 atan(x)
    XM_SYM_FUNC_SINH  = 6,  ///< 双曲正弦 sinh(x)
    XM_SYM_FUNC_COSH  = 7,  ///< 双曲余弦 cosh(x)
    XM_SYM_FUNC_TANH  = 8,  ///< 双曲正切 tanh(x)
    XM_SYM_FUNC_EXP   = 9,  ///< 指数 exp(x)
    XM_SYM_FUNC_LOG   = 10, ///< 自然对数 log(x)
    XM_SYM_FUNC_LOG10 = 11, ///< 常用对数 log10(x)
    XM_SYM_FUNC_SQRT  = 12, ///< 平方根 sqrt(x)
    XM_SYM_FUNC_ABS   = 13  ///< 绝对值 abs(x)
} XmSymFuncId;

/**
 * @brief 释放表达式句柄。[EVOLVING]
 * @param[in] e 待释放句柄；传 NULL 时无操作（空指针安全）。
 * @return XmStatus 恒返回 XM_OK。
 * @note 句柄及其内部节点由本层分配与回收，调用方不得自行释放。
 * @note 幂等性：连续两次释放**同一**句柄是未定义行为（首次释放后句柄即失效）；
 *       本函数保证的只是「传 NULL 安全」与「不同句柄各释放一次」。
 * @see XmSym_Const()
 */
XmStatus XmSym_Release(XmSymExpr e);

/**
 * @brief 构造常量节点（持有**精确有理数**）。[EVOLVING]
 * @param[in]  c   常量值（精确有理数；本层**复制**一份，调用方仍持有自己的句柄）。
 * @param[out] out 新建的常量表达式句柄（失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM c 或 out 为空。
 * @retval XM_OOM       节点或常量副本分配失败。
 * @note 常量以有理数形式保存（1/3 不会变成 0.333...）；导出为交换格式时逐字
 *       写成 `分子/分母`（06 篇 §6 锚点 3、锚点 18）。
 * @note 本入口**不承诺** `XM_UNSUPPORTED`：常量副本走 L1 的有理数复制路径，而
 *       L1 的有理数句柄**恒为单字幅值**（分子 / 分母各 ≤ 64 位）⇒ 其"尾数长度
 *       超上限"分支不可达（26 篇 A-144 逐条判读结论，见本波交付报告）⇒ 补登记它
 *       就是**扩大公共面的承诺面**（28 篇 D-81 反向风险 ①）。
 * @see XmSym_Release()
 */
XmStatus XmSym_Const(const XmRational c, XmSymExpr* out);

/**
 * @brief 构造变量节点。[EVOLVING]
 * @param[in]  name 变量名（ASCII 标识符：字母 / 数字 / 下划线，首字符非数字）。
 * @param[out] out  新建的变量表达式句柄（失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM name 为空、不是合法标识符，或 out 为空。
 * @retval XM_OOM       节点或名字副本分配失败。
 * @note 本层**不做**变量捕获或作用域分析；名字只是标识符。
 * @see XmSym_Release()
 */
XmStatus XmSym_Var(const char* name, XmSymExpr* out);

/**
 * @brief 构造 n 元加法节点（**扁平化**，不折叠）。[EVOLVING]
 * @param[in]  terms 加数数组（**调用方拥有**，本层只读并各持一份引用）。
 * @param[in]  n     加数个数（不得小于 2）。
 * @param[out] out   新建的加法表达式句柄（失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM terms 为空、n < 2、terms 中任一项为 NULL，或 out 为空。
 * @retval XM_OOM       节点或孩子数组分配失败。
 * @note 生成的节点**孩子数为 n**、树深 ≤ 2（06 篇 §6 锚点 1）；本层**不折叠**
 *       常量（构造器折叠会让「孩子数 = n」这条判据失效）。
 * @note 出参是**新建句柄**：本层不释放调用方原有的句柄（与 `XmRational_*` 的
 *       出参口径一致）。
 * @see XmSym_Mul()
 */
XmStatus XmSym_Add(const XmSymExpr* terms, int32_t n, XmSymExpr* out);

/**
 * @brief 构造 n 元乘法节点（**扁平化**，不折叠）。[EVOLVING]
 * @param[in]  factors 因子数组（**调用方拥有**，本层只读并各持一份引用）。
 * @param[in]  n       因子个数（不得小于 2）。
 * @param[out] out     新建的乘法表达式句柄（失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM factors 为空、n < 2、factors 中任一项为 NULL，或 out 为空。
 * @retval XM_OOM       节点或孩子数组分配失败。
 * @note 生成的节点**孩子数为 n**、树深 ≤ 2（06 篇 §6 锚点 1）。
 * @see XmSym_Add()
 */
XmStatus XmSym_Mul(const XmSymExpr* factors, int32_t n, XmSymExpr* out);

/**
 * @brief 构造幂节点（底数 + 精确有理指数）。[EVOLVING]
 * @param[in]  base 底数表达式（**调用方拥有**，本层持有一份引用）。
 * @param[in]  exp  指数（精确有理数；本层**复制**一份）。
 * @param[out] out  新建的幂表达式句柄（失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM base 为空、exp 为空或 out 为空。
 * @retval XM_OOM       节点或指数副本分配失败。
 * @note **构造期不限制指数**：负指数与非整次幂都允许构造（IR 层不表达值域），
 *       但**求值**时非整次幂返回 `XM_UNSUPPORTED`（结果一般是无理数，本层不
 *       表示无理数 ⇒ 不做近似降级）。
 * @note 本入口**不承诺** `XM_UNSUPPORTED`（指数副本走 L1 的有理数复制路径，其
 *       长度上限分支不可达 —— 同 `XmSym_Const` 的登记；26 篇 A-144 逐条判读结论）。
 * @see XmSym_EvaluateRational()
 */
XmStatus XmSym_Pow(const XmSymExpr base, const XmRational exp, XmSymExpr* out);

/**
 * @brief 构造命名函数节点（sin / exp / log …）。[EVOLVING]
 * @param[in]  func_id 函数标识（XmSymFuncId 之一）。
 * @param[in]  args   实参数组（**调用方拥有**；本枚举的函数皆为一元 ⇒ n 恒为 1）。
 * @param[in]  n      实参个数（必须与该函数的元数一致）。
 * @param[out] out    新建的函数表达式句柄（失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM func_id 不在枚举范围内、n 与元数不符、args 为空、
 *                            args 中任一项为 NULL，或 out 为空。
 * @retval XM_OOM       节点或孩子数组分配失败。
 * @note 本版**可构造**但**不可求值**：求值路径遇到函数节点返回
 *       `XM_UNSUPPORTED`（能力缺失，不是输入非法）。
 * @see XmSym_EvaluateRational()
 */
XmStatus XmSym_Func(int32_t func_id, const XmSymExpr* args, int32_t n, XmSymExpr* out);

/**
 * @brief 结构相等判定（节点种类 + 常量的精确有理值 + 变量名 + 孩子序列）。[EVOLVING]
 * @param[in]  a   左表达式句柄。
 * @param[in]  b   右表达式句柄。
 * @param[out] out 判定结果：1（相等）或 0（不等）（失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM a、b 或 out 为空。
 * @note 这是**结构**相等，不是语义相等：`(x+1)` 与 `(1+x)` 结构不同 ⇒ 判不等。
 * @note 交换格式**不保证规范化**（06 篇 §4.3）⇒ 消费者**不得**用文本比较代替
 *       本判定。
 * @see XmSym_ExportXsx()
 */
XmStatus XmSym_StructuralEqual(const XmSymExpr a, const XmSymExpr b, int32_t* out);

#ifdef __cplusplus
} /* extern "C" */
#endif

#endif /* XMATH_SYMBOLIC_EXPR_H */
