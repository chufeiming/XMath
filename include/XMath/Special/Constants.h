/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Constants.h
 *  模块:   special（L7 特殊函数） / constants（数学常量族）
 *  职责:   双段存储的数学常量（f64 视图 + 十进制真值串）公共契约面
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 双段存储**：公共面给「f64 视图 + 十进制串」两段，**不暴露 long double
 *      字段**——long double 的精度**平台相关**（03 篇 §2.1：AArch64 上等于 f64）⇒
 *      暴露它等于让同一常量在不同平台给出不同的"高精度视图"。跨平台一致的高精度
 *      载体是**十进制串**（11 篇 §4.14 的诚实说明）。
 *
 *      **R2 digits 指向库拥有的静态只读存储**：生命周期 = 进程 ⇒ 调用方**不得释放、
 *      不得修改**；两次查询返回**同一指针**（可作"同一常量"的判定依据）。
 *
 *      **R3 f64 视图必须以精确位模式存**：ABI 门禁记录 `constexpr` 常量的十六进制
 *      位模式，而十进制文本在不同 libstdc++/MSVC 上的 round-trip 可能给出不同位
 *      ⇒ 位模式写成十六进制浮点字面量，不是十进制文本的转换结果。
 *
 *      **R4 常量的十进制真值由高精度离线脚本生成**：π / e / γ / Catalan /
 *      Glaisher 的 110 位十进制串见 src/Special/Constants/Constants.cpp 的表；
 *      γ 的真值用两种等价的 Euler–Maclaurin 公式交叉校验到 1e-80。
 *------------------------------------------------------------------------------
 *  依赖:   core/precision（XmErrBound）、core/status（XmStatus）
 *  导出:   XmMathConst、XmSpecial_ConstPi、XmSpecial_ConstE、XmSpecial_ConstEuler、
 *          XmSpecial_ConstCatalan、XmSpecial_ConstGlaisher
 *  不变量: 同一常量两次查询返回**同一 digits 指针**；value 的位模式与十进制串
 *          前 17 位相符
 *  线程:   reentrant（只读静态存储）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（L7 第二批：常量族公共契约）
 *============================================================================*/
#ifndef XMATH_SPECIAL_CONSTANTS_H
#define XMATH_SPECIAL_CONSTANTS_H

#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"

#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/**
 * 数学常量的双段存储视图。[STABLE]
 * @note 布局遵循 22 篇 §2.1：`structSize` 承担版本化，`reserved[]` 固定 sizeof。
 * @note `digits` 指向**库拥有的静态只读存储**（生命周期 = 进程）：调用方**不得
 *       释放、不得修改**。
 */
typedef struct XmMathConst {
    uint32_t structSize;   ///< 调用方必须填 `sizeof(XmMathConst)`（版本化，22 篇 §2.1）
    double value;          ///< f64 视图（位模式由库写死，见 R3）
    const char* digits;    ///< 十进制真值串（≥ 100 位有效数字，库拥有，只读）
    uint32_t reserved[2];  ///< 布局稳定槽位（调用方必须置 0，22 篇 §2.1）
} XmMathConst;

/**
 * @brief 取 π 的双段视图。[STABLE]
 * @param[out] out 常量视图（成功时整体写入；失败时不写）
 * @return 状态码
 * @retval XM_OK         成功
 * @retval XM_BAD_PARAM  `out` 为空指针，或 `out->structSize` 与 `sizeof(XmMathConst)`
 *                       不匹配（版本不匹配，22 篇 §3.1）
 * @note `out->digits` 为库拥有的静态只读串（≥ 100 位），**不得释放或修改**。
 * @warning 失败路径**不写** `out` 的任何字段（22 篇 §3.1）。
 * @see XmSpecial_ConstE, XmSpecial_ConstEuler
 */
XmStatus XmSpecial_ConstPi(XmMathConst* out);

/**
 * @brief 取 e 的双段视图。[STABLE]
 * @param[out] out 常量视图（成功时整体写入；失败时不写）
 * @return 状态码
 * @retval XM_OK         成功
 * @retval XM_BAD_PARAM  `out` 为空指针，或 `structSize` 不匹配
 * @note `out->digits` 为库拥有的静态只读串（≥ 100 位），**不得释放或修改**。
 * @warning 失败路径**不写** `out` 的任何字段（22 篇 §3.1）。
 * @see XmSpecial_ConstPi
 */
XmStatus XmSpecial_ConstE(XmMathConst* out);

/**
 * @brief 取 Euler–Mascheroni 常数 γ 的双段视图。[STABLE]
 * @param[out] out 常量视图（成功时整体写入；失败时不写）
 * @return 状态码
 * @retval XM_OK         成功
 * @retval XM_BAD_PARAM  `out` 为空指针，或 `structSize` 不匹配
 * @note `out->digits` 为库拥有的静态只读串（≥ 100 位），**不得释放或修改**。
 * @warning 失败路径**不写** `out` 的任何字段（22 篇 §3.1）。
 * @see XmSpecial_ConstPi
 */
XmStatus XmSpecial_ConstEuler(XmMathConst* out);

/**
 * @brief 取 Catalan 常数 G 的双段视图。[STABLE]
 * @param[out] out 常量视图（成功时整体写入；失败时不写）
 * @return 状态码
 * @retval XM_OK         成功
 * @retval XM_BAD_PARAM  `out` 为空指针，或 `structSize` 不匹配
 * @note 路径：`G = Σ (−1)^n/(2n+1)²`（交错级数 + Euler 变换加速）。
 * @note `out->digits` 为库拥有的静态只读串（≥ 100 位），**不得释放或修改**。
 * @warning 失败路径**不写** `out` 的任何字段（22 篇 §3.1）。
 * @see XmSpecial_ConstGlaisher
 */
XmStatus XmSpecial_ConstCatalan(XmMathConst* out);

/**
 * @brief 取 Glaisher–Kinkelin 常数 A 的双段视图。[STABLE]
 * @param[out] out 常量视图（成功时整体写入；失败时不写）
 * @return 状态码
 * @retval XM_OK         成功
 * @retval XM_BAD_PARAM  `out` 为空指针，或 `structSize` 不匹配
 * @note 路径：`ln A = 1/12 − ζ′(−1)`，而 `ζ′(−1)` 由函数方程在 s = −1 处求导
 *       化为 `ζ′(2)`（收敛级数 `−Σ ln n / n²`）⇒ **不需要** L1 的 Bernoulli 原语。
 * @note `out->digits` 为库拥有的静态只读串（≥ 100 位），**不得释放或修改**。
 * @warning 失败路径**不写** `out` 的任何字段（22 篇 §3.1）。
 * @see XmSpecial_ConstCatalan
 */
XmStatus XmSpecial_ConstGlaisher(XmMathConst* out);

#ifdef __cplusplus
} /* extern "C" */
#endif

#endif /* XMATH_SPECIAL_CONSTANTS_H */
