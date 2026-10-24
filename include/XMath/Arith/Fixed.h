/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Fixed.h
 *  模块:   arith（L0 精确与任意精度算术） / fixed（二进制定标数）
 *  职责:   XmFixed 不透明句柄的公共 ABI：小数位固定的定点数、溢出可检测的运算
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 小数位数是实例的不可变属性**：04 篇 §2.4 第 5 条明文——把 `fracBits`
 *      做成可变字段会让定标数退化成 `XmBigReal` 的特例，定标数存在的意义（可预测
 *      的位宽与确定性的舍入）就没了。故 `XmFixed_New` 之后该字段恒定，任何运算都
 *      不改写它（04 篇 §6 锚点 9）。
 *
 *      **R2 溢出必须可检测，且不静默饱和**：值 = `sign × units × 2^-fracBits`，
 *      `units` 为 64 位整数字面量。运算结果装不下时返回 XM_NUMERIC，**不**饱和到
 *      INT64_MAX（饱和会静默改变数学语义，调用方无从察觉；04 篇 §4.2 纪律 4）。
 *
 *      **R3 加减要求两个操作数的小数位相同**：小数位不同的加减没有唯一答案——要
 *      补齐就得引入舍入，而舍入模式必须由调用方显式给出（04 篇 §4.4 纪律 7）。
 *      本层不自带舍入模式枚举，故显式判 XM_BAD_PARAM，而不是悄悄按某个模式截断。
 *      乘法不同：两个定标数之积**精确地**是 `fracBits_a + fracBits_b` 位小数，
 *      不需要舍入。
 *
 *      **R4 定标数不是区间、不是球**：`XmFixed` 是**精确定点**，其运算结果精确，
 *      误差恒为 0，故不设误差界出参（03 篇 §8 范式 1 的例外）。它与普通实数的
 *      互转需要显式舍入模式，属转换层的职责（04 篇 §4.4 纪律 7），不在本头。
 *------------------------------------------------------------------------------
 *  依赖:   core/status
 *  导出:   XmFixed、XmFixed_Release、XmFixed_Copy、XmFixed_New、XmFixed_FromI64、
 *          XmFixed_FromUnits、XmFixed_Units、XmFixed_FracBits、XmFixed_Sign、
 *          XmFixed_IsZero、XmFixed_Add、XmFixed_Sub、XmFixed_Mul、XmFixed_Cmp、
 *          XmFixed_ToI64、XmFixed_MaxFracBits
 *  不变量: XmFixed_New 之后 frac_bits 恒定；值恒为 sign × units × 2^-frac_bits
 *          且 units 为非负幅值（符号由 sign 承担）；失败路径不改写任何出参
 *  线程:   immutable（无全局可变状态；句柄本身不作线程共享）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-20  rev1  初版（W2-O202：L0-Arith 定标数契约）
 *      2026-10-25  rev2  W-N4a：补登记 `@retval XM_OOM`（**签名与 ABI 零漂移**，
 *                    只增承诺面、不改既有 `@retval` 行）：`XmFixed_FromI64` /
 *                    `XmFixed_FromUnits` / `XmFixed_Add` / `XmFixed_Sub` /
 *                    `XmFixed_Mul` 共 **5** 条（依据：实现真会返回 XM_OOM ——
 *                    句柄/结果句柄分配失败）
 *============================================================================*/
#ifndef XMATH_ARITH_FIXED_H
#define XMATH_ARITH_FIXED_H

#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"

#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/// 定标数句柄（**布局私有**，只经 `XmFixed_*` 接口访问）[STABLE]
/// @note 语义：二进制定点，值 = `sign × units × 2^-frac_bits`；
///       `frac_bits` 创建后恒定；`units` 为非负的 64 位幅值，符号由 `sign` 承担。
typedef struct XmFixedOpaque* XmFixed;

/**
 * @brief 释放定标数句柄。[STABLE]
 * @param[in] v 待释放句柄；传 NULL 时无操作（空指针安全）。
 * @return XmStatus 恒返回 XM_OK。
 * @warning 释放后的句柄不得再被使用。
 * @see XmFixed_Copy()
 */
XmStatus XmFixed_Release(XmFixed v);

/**
 * @brief 显式复制定标数（值语义的安全实现）。[STABLE]
 * @param[in]  v   源句柄。
 * @param[out] out 新建的副本（失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM v 为空或 out 为空。
 * @retval XM_OOM       分配失败。
 * @note 副本与源互不共享状态。
 * @see XmFixed_Release()
 */
XmStatus XmFixed_Copy(const XmFixed v, XmFixed* out);

/**
 * @brief 新建一个取值为零的定标数。[STABLE]
 * @param[in]  frac_bits 二进制小数位数，取值 0..63（超出判 XM_UNSUPPORTED）。
 * @param[out] out       新建句柄（失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM out 为空。
 * @retval XM_UNSUPPORTED frac_bits 超出本类型可表示范围（能力边界）。
 * @retval XM_OOM       分配失败。
 * @note 小数位数**在此刻确定**，此后该实例的该字段恒定（04 篇 §2.4 第 5 条）。
 * @see XmFixed_FracBits()
 */
XmStatus XmFixed_New(int32_t frac_bits, XmFixed* out);

/**
 * @brief 由整数部分构造定标数（精确缩放，小数部分为 0）。[STABLE]
 * @param[in]  value     整数值（小数部分恒为 0）。
 * @param[in]  frac_bits 二进制小数位数，取值 0..63。
 * @param[out] out       新建句柄（失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM out 为空。
 * @retval XM_UNSUPPORTED frac_bits 超出本类型可表示范围（能力边界）。
 * @retval XM_NUMERIC    缩放后装不下（|value| 超过 2^(63-frac_bits)-1，溢出可检测）。
 * @retval XM_OOM       内存不足：句柄分配失败。
 * @note 缩放是精确的左移，不引入舍入；值 = `value`（小数部分为 0）。
 * @note 要构造**带小数部分**的值，用 `XmFixed_FromUnits`（直接给原始单位数）。
 * @see XmFixed_FromUnits(), XmFixed_New()
 */
XmStatus XmFixed_FromI64(int64_t value, int32_t frac_bits, XmFixed* out);

/**
 * @brief 由原始单位数构造定标数（可带小数部分）。[STABLE]
 * @param[in]  units     带符号的原始单位数；值 = `units × 2^-frac_bits`。
 * @param[in]  frac_bits 二进制小数位数，取值 0..63。
 * @param[out] out       新建句柄（失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM out 为空。
 * @retval XM_UNSUPPORTED frac_bits 超出本类型可表示范围（能力边界）。
 * @retval XM_NUMERIC    幅值装不下（|units| 超出可表示的幅值范围）。
 * @retval XM_OOM       内存不足：句柄分配失败。
 * @note 与 `XmFixed_Units` 互为逆运算：构造进去的单位数原样取回。
 * @note 幅值以**非负量 + 符号**存储，故 |units| = 2^63（INT64_MIN）不可表示
 *       （幅值上限为 2^63-1）⇒ 判 XM_NUMERIC，不静默取反。
 * @see XmFixed_Units(), XmFixed_FromI64()
 */
XmStatus XmFixed_FromUnits(int64_t units, int32_t frac_bits, XmFixed* out);

/**
 * @brief 取定标数的原始单位数（带符号；与 `XmFixed_FromUnits` 互逆）。[STABLE]
 * @param[in]  v     定标数句柄。
 * @param[out] units 带符号的原始单位数（值 = units × 2^-frac_bits）（失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM v 或 units 为空。
 * @note 零的原始单位数恒为 0（不存在 -0）。
 * @see XmFixed_Sign()
 */
XmStatus XmFixed_Units(const XmFixed v, int64_t* units);

/**
 * @brief 取定标数的小数位数（创建时固定，生命周期内不变）。[STABLE]
 * @param[in]  v         定标数句柄。
 * @param[out] frac_bits 二进制小数位数（失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM v 或 frac_bits 为空。
 * @see XmFixed_New()
 */
XmStatus XmFixed_FracBits(const XmFixed v, int32_t* frac_bits);

/**
 * @brief 取定标数的符号。[STABLE]
 * @param[in]  v    定标数句柄。
 * @param[out] sign 符号：-1（负）、0（零）、+1（正）（失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM v 或 sign 为空。
 * @note 零的符号恒为 0（不存在 -0）。
 * @see XmFixed_IsZero()
 */
XmStatus XmFixed_Sign(const XmFixed v, int32_t* sign);

/**
 * @brief 判定定标数是否为零。[STABLE]
 * @param[in]  v      定标数句柄。
 * @param[out] is_zero 结果：0（非零）或 1（零）（失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM v 或 is_zero 为空。
 * @see XmFixed_Sign()
 */
XmStatus XmFixed_IsZero(const XmFixed v, int32_t* is_zero);

/**
 * @brief 定标数加法（精确，溢出可检测）。[STABLE]
 * @param[in]  a   左操作数。
 * @param[in]  b   右操作数（**小数位数须与 a 相同**）。
 * @param[out] out 结果句柄（失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM a / b / out 为空，或两个操作数的小数位数不同。
 * @retval XM_NUMERIC    结果装不下（溢出可检测，不饱和）。
 * @retval XM_OOM       内存不足：结果句柄分配失败。
 * @note 小数位数不同即判坏参数：本层不自带舍入模式，补齐小数位必须由调用方显式
 *       指定舍入方式（04 篇 §4.4 纪律 7）。
 * @see XmFixed_Sub(), XmFixed_Mul()
 */
XmStatus XmFixed_Add(const XmFixed a, const XmFixed b, XmFixed* out);

/**
 * @brief 定标数减法（精确，溢出可检测）。[STABLE]
 * @param[in]  a   被减数。
 * @param[in]  b   减数（**小数位数须与 a 相同**）。
 * @param[out] out 结果句柄（失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM a / b / out 为空，或两个操作数的小数位数不同。
 * @retval XM_NUMERIC    结果装不下（溢出可检测，不饱和）。
 * @retval XM_OOM       内存不足：结果句柄分配失败。
 * @see XmFixed_Add()
 */
XmStatus XmFixed_Sub(const XmFixed a, const XmFixed b, XmFixed* out);

/**
 * @brief 定标数乘法（精确，无需舍入）。[STABLE]
 * @param[in]  a   左操作数。
 * @param[in]  b   右操作数。
 * @param[out] out 结果句柄（失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM a / b / out 为空。
 * @retval XM_UNSUPPORTED 结果的小数位数（两者之和）超出本类型可表示范围。
 * @retval XM_NUMERIC    结果装不下（幅值溢出）。
 * @retval XM_OOM       内存不足：结果句柄分配失败。
 * @note 结果的小数位数为 `frac_bits(a) + frac_bits(b)`——两个定标数之积**精确地**
 *       是该小数位数的定点数，故本运算不引入任何舍入。
 * @see XmFixed_Add()
 */
XmStatus XmFixed_Mul(const XmFixed a, const XmFixed b, XmFixed* out);

/**
 * @brief 定标数比较（精确）。[STABLE]
 * @param[in]  a    左操作数。
 * @param[in]  b    右操作数。
 * @param[out] sign 比较结果：-1（a < b）、0（a == b）、+1（a > b）（失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM a / b / sign 为空。
 * @note 小数位数不同的两个操作数也可比较（比较按数学值进行，不引入舍入）。
 * @see XmFixed_Add()
 */
XmStatus XmFixed_Cmp(const XmFixed a, const XmFixed b, int32_t* sign);

/**
 * @brief 定标数取整数部分（向零截断）。[STABLE]
 * @param[in]  v   定标数句柄。
 * @param[out] out 整数部分（向零截断；失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM v 或 out 为空。
 * @note 小数位数为 0 时结果与原值逐位相同；否则丢弃小数部分（截断方向恒为向零）。
 * @see XmFixed_Units()
 */
XmStatus XmFixed_ToI64(const XmFixed v, int64_t* out);

/**
 * @brief 查询本类型可表示的最大小数位数（能力边界查询）。[STABLE]
 * @param[out] bits 小数位数上限（失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM bits 为空。
 * @note 上限来自 64 位幅值的可缩放性：小数位数为 f 时最大整数部分为 2^(63-f)-1。
 * @see XmFixed_New()
 */
XmStatus XmFixed_MaxFracBits(int32_t* bits);

#ifdef __cplusplus
} /* extern "C" */
#endif

#endif /* XMATH_ARITH_FIXED_H */
