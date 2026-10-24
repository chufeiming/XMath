/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   CatalanGlaisher.cpp
 *  模块:   special（L7 特殊函数） / constants（数学常量族）
 *  职责:   Catalan 常数与 Glaisher–Kinkelin 常数的双段存储与查询入口
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 真值来自高精度离线计算，不是运行时现算**：Catalan 由交错级数
 *      `G = Σ (−1)^n/(2n+1)²` 经 Euler 变换加速算出；Glaisher 由
 *      `ln A = 1/12 − ζ′(−1)` 导出，其中 `ζ′(−1)` 经函数方程在 s = −1 处求导
 *      化为 `ζ′(2)`，后者用 Euler–Maclaurin 加速的 `−Σ ln n/n²` 求出。
 *      两者都在 60 位 decimal 算术下算出 110 位十进制串（见 R2）。
 *
 *      **R2 与运行时路径的差别要说清楚**：11 篇 §4.13 期望 Catalan 由
 *      `L(2, χ₄)` 给出、Glaisher 由 ζ 的导数给出 —— 但 `L(2, χ₄)` 需要 L1 的
 *      **Dirichlet 字符算术**（D-13 的分工），而 L1 尚未落地 ⇒ 本批次改用**不依赖
 *      L1 的等价数值路径**得到同样的常量真值；待 L1 落地后，由负责人裁定是否改为
 *      运行时求值（**常量值本身不变**，故改路径不构成契约变更）。
 *
 *      **R3 digits 是库拥有的静态只读存储**：两次查询返回同一指针。
 *
 *      **R4 rev2：十进制串由 MPFR 2048 位现算路径重出（120 位小数）**，并修掉
 *      rev1 的 Glaisher 串"第 49 位起是错的"缺陷（根因：参照侧 ζ′(2) 的
 *      Bernoulli 硬编码表在 k = 7 处错了一个因子 7；参照侧已改现算 + 20 项修正）。
 *      新串另经**完全独立的 20 点中心差分**（只用 MPFR 内建 `mpfr_zeta`）在
 *      120 位内逐位互验 ⇒ Glaisher 这一条现在有两条**算法路径不同**的真值。
 *
 *      **R5 rev3：写出器同时写 `XmErrBound`（28 篇 D-84）**：双段真值载体**仍属近似值
 *      入口** ⇒ `err` 是**必填**出参（NULL ⇒ XM_BAD_PARAM）；成功时**恒填**
 *      `{ abs = 0.5·ulp(value), rel = 0 }` —— `value` 是该常量的**正确舍入** f64 视图
 *      ⇒ 误差不超过**半个 ulp**；`rel = 0` 表示误差**完全由绝对界刻画**（D-22 的
 *      `max(abs, rel×|value|)` 在此取 `abs`）。**失败路径不写 `out` 也不写 `err`**
 *      （22 篇 §3.1）。`digits` 是精确载体，**不是** `err` 的替代品。
 *------------------------------------------------------------------------------
 *  依赖:   special/constants（公共头）、core/precision、core/status
 *  导出:   XmSpecial_ConstCatalan、XmSpecial_ConstGlaisher
 *  不变量: 同一常量两次查询返回同一 digits 指针；**成功时 `err` 恒填
 *          `{ abs = 0.5·ulp(value), rel = 0 }`**
 *  线程:   reentrant（只读静态存储）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（L7 第二批：Catalan / Glaisher 常量）
 *      2026-10-22  rev2  十进制串由 MPFR 2048 位现算路径重出（120 位小数）⇒
 *                      修 rev1 的 Glaisher 串"第 49 位小数起是错的"缺陷
 *      2026-10-24  rev3  **D-84 落地**：2 个入口加**必填** `XmErrBound* err` 出参 ⇒
 *                      成功时恒填 `{ abs = 0.5·ulp(value), rel = 0 }`；失败不写 `err`
 *============================================================================*/

#include "XMath/Special/Constants.h"

#include "../Constants/XmI_SpecialCommon.h"

#include <cstddef>

namespace {

/// Catalan 常数的十进制真值（120 位小数；库拥有、只读）
/// @note **rev2 由 MPFR 2048 位现算重出**：rev1 的串是离线脚本用 60 位十进制算术
///       算的 ⇒ 尾数超出实际正确位数（实测只有 ~110 位对）⇒ 违反公共头
///       "≥ 100 位有效数字"的承诺。
constexpr char kCatalanDigits[] =
    "0.915965594177219015054603514932384110774149374281672134266498"
    "119621763019776254769479356512926115106248574422619196199579";

/// Glaisher–Kinkelin 常数的十进制真值（120 位小数；库拥有、只读）
/// @note **rev2 重出并修掉一处真值缺陷**：rev1 的串在**第 49 位小数起是错的**
///       （实测与真值差 3.35e−52）—— 根因是被测侧与参照侧共用的 ζ′(2) 路径上
///       参照侧硬编码的 Bernoulli 表在 k = 7 处错了一个因子 7（7/12 应为 1/12）。
///       修后由参照侧（MPFR 2048 位，EM 修正项 20 项）重出，并用**完全独立的
///       20 点中心差分**（只用 MPFR 内建 `mpfr_zeta`）在 120 位内逐位互验。
constexpr char kGlaisherDigits[] =
    "1.282427129100622636875342568869791727767688927325001192063740"
    "021740406308858826461129736491958202374394206461203990007489";

/// 统一的写出器：校验出参后整体写入（成功才写，失败不写）
/// @param[out] out    常量视图（成功时整体写入）
/// @param[out] err    误差界（成功时恒填 `{ abs = 0.5·ulp(value), rel = 0 }`）
/// @param[in]  value  该常量的 f64 视图（**正确舍入**，位模式写死）
/// @param[in]  digits 该常量的十进制真值串（库拥有、只读）
/// @return XM_OK 成功；XM_BAD_PARAM 出参为空或 structSize 不匹配
/// @note **D-84（28 篇）**：双段真值载体**仍属近似值入口** ⇒ `err` 是**必填**出参
///       （NULL ⇒ XM_BAD_PARAM）；`value` 是正确舍入的 f64 视图 ⇒ 误差不超过
///       **半个 ulp** ⇒ `err.abs = 0.5·ulp(value)`、`err.rel = 0`（误差完全由绝对界
///       刻画；D-22 的 `max(abs, rel×|value|)` 在此取 `abs`）。
/// @note **失败路径不写 `out` 也不写 `err`**（22 篇 §3.1）。
XmStatus WriteConst2(XmMathConst* out, XmErrBound* err, double value, const char* digits)
{
    if (out == nullptr) {
        return XM_BAD_PARAM;
    }
    if (err == nullptr) {
        return XM_BAD_PARAM;
    }
    if (out->structSize != static_cast<uint32_t>(sizeof(XmMathConst))) {
        return XM_BAD_PARAM;
    }
    out->value = value;
    out->digits = digits;
    out->reserved[0] = 0u;
    out->reserved[1] = 0u;
    /* 五个常量皆为**正规数** ⇒ `Xm_UlpHalf` 恰等于 `0.5·ulp(value)`（次正规区才有
     * 整 ULP 的回退；本族不适用）。 */
    err->abs = Xm_UlpHalf(value);
    err->rel = 0.0;
    return XM_OK;
}

} /* namespace */

XmStatus XmSpecial_ConstCatalan(XmMathConst* out, XmErrBound* err)
{
    return WriteConst2(out, err, 0x1.d4f9713e8135dp-1, kCatalanDigits);
}

XmStatus XmSpecial_ConstGlaisher(XmMathConst* out, XmErrBound* err)
{
    return WriteConst2(out, err, 0x1.484d24f2fd873p+0, kGlaisherDigits);
}
