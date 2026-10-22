/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Constants.cpp
 *  模块:   special（L7 特殊函数） / constants（数学常量族）
 *  职责:   π / e / γ 的双段存储表与查询入口
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 位模式写死，十进制串由高精度离线脚本生成**：f64 视图用十六进制浮点
 *      字面量（位模式唯一，ABI 门禁可直接记录）；十进制串由 60 位 decimal 算术的
 *      一次性脚本算出（π 用 Gauss–Legendre AGM，e 用级数，γ 用 Euler–Maclaurin
 *      并用两种等价公式交叉校验到 1e-80）。
 *      **rev2：十进制串改由 MPFR 2048 位现算路径重出（120 位小数）** —— rev1 的
 *      串是 60 位十进制算术算的，**尾数超出实际正确位数**（实测 e 印 199 位小数
 *      只有 ~172 位对、γ 印 128 位只有 ~108 位对）⇒ 违反公共头"≥ 100 位有效
 *      数字"的承诺；新串的每一位都经参照侧的数值口径判据逐位核对。
 *
 *      **R2 digits 是库拥有的静态只读存储**：生命周期 = 进程；两次查询返回**同一
 *      指针**（可作"同一常量"的判定依据，11 篇 §6 锚点 21）。
 *
 *      **R3 structSize 是版本化机制**：`out->structSize` 与 `sizeof(XmMathConst)`
 *      不匹配 ⇒ XM_BAD_PARAM（22 篇 §3.1 / 23 篇 §4）。
 *------------------------------------------------------------------------------
 *  依赖:   special/constants（公共头）、core/precision、core/status
 *  导出:   XmSpecial_ConstPi、XmSpecial_ConstE、XmSpecial_ConstEuler
 *  不变量: 同一常量两次查询返回同一 digits 指针；value 与 digits 前 17 位相符
 *  线程:   reentrant（只读静态存储）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（L7 第二批：π/e/γ 常量表）
 *      2026-10-22  rev2  十进制串由 MPFR 2048 位现算路径重出（120 位小数）⇒
 *                      修 rev1 的"串超出实际正确位数"缺陷（e/γ 的尾数原本是错的）
 *============================================================================*/

#include "XMath/Special/Constants.h"

#include "../Constants/XmI_SpecialCommon.h"

#include <cstddef>

namespace {

/// 十进制真值串（库拥有、只读；生命周期 = 进程）
/// @note **rev2 由 MPFR 2048 位现算重出（120 位小数，四舍五入）**：rev1 的串是
///       离线脚本用 60 位十进制算术算的 ⇒ **尾数超出实际正确位数**（实测：
///       e 的串印了 199 位小数却只有 ~172 位对、γ 印 128 位只有 ~108 位对）
///       ⇒ 违反公共头"≥ 100 位有效数字"的承诺。现由参照侧的 MPFR 2048 位
///       路径（π/e/γ 用 MPFR 内建常量）重出并按 120 位小数打印。
constexpr char kPiDigits[] =
    "3.141592653589793238462643383279502884197169399375105820974944"
    "592307816406286208998628034825342117067982148086513282306647";
constexpr char kEDigits[] =
    "2.718281828459045235360287471352662497757247093699959574966967"
    "627724076630353547594571382178525166427427466391932003059922";
constexpr char kEulerDigits[] =
    "0.577215664901532860606512090082402431042159335939923598805767"
    "234884867726777664670936947063291746749514631447249807082481";

/// 统一的写出器：校验 structSize 后整体写入（成功才写，失败不写）
XmStatus WriteConst(XmMathConst* out, double value, const char* digits)
{
    if (out == nullptr) {
        return XM_BAD_PARAM;
    }
    if (out->structSize != static_cast<uint32_t>(sizeof(XmMathConst))) {
        return XM_BAD_PARAM;
    }
    out->value = value;
    out->digits = digits;
    out->reserved[0] = 0u;
    out->reserved[1] = 0u;
    return XM_OK;
}

} /* namespace */

XmStatus XmSpecial_ConstPi(XmMathConst* out)
{
    return WriteConst(out, xm::sp::kPi, kPiDigits);
}

XmStatus XmSpecial_ConstE(XmMathConst* out)
{
    return WriteConst(out, xm::sp::kE, kEDigits);
}

XmStatus XmSpecial_ConstEuler(XmMathConst* out)
{
    return WriteConst(out, xm::sp::kEulerGamma, kEulerDigits);
}
