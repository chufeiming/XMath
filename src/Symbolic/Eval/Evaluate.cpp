/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Evaluate.cpp
 *  模块:   symbolic（L2 符号代数对接层） / eval（f64 求值入口）
 *  职责:   常量子式的 f64 求值（精确有理 → f64，误差界由契约推导）
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 覆盖边界与精确入口完全一致**：f64 入口 = 「精确有理求值」+「一次
 *      转换」⇒ 两者共用 `XmI_EvalExact` 这一份实现（01 篇 §7 第 2 条）⇒
 *      **不让两个入口的语义分叉**。因此：常量子式（无自由变量）+ 有理常量 +
 *      整次幂才可求值；含变量 ⇒ `XM_BAD_PARAM`；非整次幂 / 命名函数 ⇒
 *      `XM_UNSUPPORTED`；`0^负整数` ⇒ `XM_DOMAIN`。
 *
 *      **R2 转换必须走 L0-Arith 的公共入口**：`XmRational_ToDouble`（02 篇 §4.1
 *      单一实现点）⇒ 本层**不自研**第二份「有理数 → double」。该入口的契约是
 *      **相对误差上界** `|v − q| / |q| ≤ 2^-51`（真值 q，转换结果 v）。
 *
 *      **R3 误差界由「契约」推导，不是由「观测」反推**（用转换后的 double 再
 *      算一遍误差 = 自我确认 = 零判据力）。推导：
 *          ① 契约：`|v − q| ≤ |q| · 2^-51`
 *          ② 三角不等式：`|q| ≤ |v| + |q − v| ≤ |v| + |q| · 2^-51`
 *             ⇒ `|q| · (1 − 2^-51) ≤ |v|` ⇒ `|q| ≤ |v| / (1 − 2^-51)`
 *          ③ 代入 ①：`|v − q| ≤ |v| · 2^-51 / (1 − 2^-51) ≤ |v| · 2^-50`
 *             （末步：`2^-51 ≤ 2^-50·(1 − 2^-51)` ⇔ `2^-101 ≤ 2^-51` ⇒ 成立）
 *      ⇒ 取 **`err.abs = |v| · 2^-50`**（相对契约上界有 2 倍余量，必为上界）、
 *      **`err.rel = 2^-50`**（`XmErrBound` 的语义是
 *      `|真值 − 近似| ≤ abs + rel·|真值|`，03 篇 §3.1 ⇒ 两者取同一量级时
 *      仍然合法且更紧）。真值为零时 `err.abs = 0`、`err.rel = 0`。
 *
 *      **R4 可判定性是 `XM_CERT_BOUNDED`**（03 篇 §4：「有有效误差界，但结论
 *      未必可判定」）：**不是** `XM_CERT_EXACT`（f64 结果不精确），**不是**
 *      `XM_CERT_UNVERIFIED`（本路径的误差界**可证**）。
 *
 *      **R5 失败时三个出参一字未动**（03 篇 §3.3）：失败路径**不写** `value` /
 *      `err` / `cert`；调用方传入的哨兵值在返回后**逐字节不变**。
 *
 *      **R6 失败码原样传播**：精确求值与转换各自的失败码**原样**返回
 *      （`XM_BAD_PARAM` / `XM_UNSUPPORTED` / `XM_DOMAIN`）⇒ 调用方能分辨
 *      「输入不合法」/「能力缺失」/「值域外」三类（06 篇 §5 ③）。
 *------------------------------------------------------------------------------
 *  依赖:   core/status、core/precision、arith/rational、symbolic/eval、
 *           symbolic/internal（Ir.hpp）
 *  导出:   XmSym_Evaluate
 *  不变量: ① 成功 ⇒ cert == XM_CERT_BOUNDED 且 err.abs / err.rel 满足 03 篇 §3.1
 *              的误差界公式；② 失败路径不改写任何出参；③ 覆盖边界与
 *              `XmSym_EvaluateRational` 完全一致
 *  线程:   reentrant（无共享可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-23  rev1  初版（R7-WE：L2 符号代数对接层落地 —— f64 求值恒定拒绝）
 *      2026-10-23  rev2  **解除恒定拒绝**（R7-WE f64 波次）：L0-Arith 的
 *                         `XmRational_ToDouble` 已交卷验收 ⇒ 本入口接上该转换，
 *                         误差界按 R3 的推导给出，cert = XM_CERT_BOUNDED
 *============================================================================*/
#include "XMath/Symbolic/Eval.h"

#include "Symbolic/Internal/Ir.hpp"

#include <cmath>

namespace {

/// 误差界的相对上界（**由契约推导**，推导全文见盒式头 R3；不是观测反推）
constexpr double kRelBound = 0x1p-50;

} /* namespace */

XmStatus XmSym_Evaluate(const XmSymExpr e, const XmVarBinding* binds, int32_t nbind,
                        double* value, XmErrBound* err, XmCert* cert)
{
    if ((e == nullptr) || (value == nullptr) || (err == nullptr) || (cert == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (nbind < 0) {
        return XM_BAD_PARAM;
    }
    if ((nbind > 0) && (binds == nullptr)) {
        return XM_BAD_PARAM;
    }
    /* 本版**不做变量替换**：常量子式的定义是「不含任何变量节点」⇒ binds 只
     * 被校验形状，不参与求值（与精确入口同口径；见公共头的说明段）。 */
    XmRational exact = nullptr;
    XmStatus st = xm::sym::XmI_EvalExact(e, &exact);
    if (!XM_SUCCEEDED(st)) {
        return st;   /* 失败码原样传播；出参一字未动 */
    }
    int32_t isZero = 0;
    st = XmRational_IsZero(exact, &isZero);
    if (!XM_SUCCEEDED(st)) {
        XmRational_Release(exact);
        return st;
    }
    double v = 0.0;
    st = XmRational_ToDouble(exact, &v);
    XmRational_Release(exact);
    if (!XM_SUCCEEDED(st)) {
        return st;   /* 转换失败（如上溢）⇒ 失败码原样传播；出参一字未动 */
    }

    /* 误差界：**由契约推导**（盒式头 R3）⇒ `err.abs = |v| · 2^-50` 是真上界；
     * 真值为零时绝对界恒为 0、相对界取 0（零的相对误差无定义）。 */
    const double absBound = std::fabs(v) * kRelBound;
    const double relBound = (isZero != 0) ? 0.0 : kRelBound;
    *value = v;
    err->abs = absBound;
    err->rel = relBound;
    *cert   = XM_CERT_BOUNDED;
    return XM_OK;
}
