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
 *      **R2 转换必须走 L0-Arith 的公共入口**：`XmRational_ToDouble`（**D-13
 *      单一实现点原则**：05 篇 §4.4、26 篇 §3.6 C4）⇒ 本层**不自研**第二份
 *      「有理数 → double」。该入口的契约是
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
 *      **`err.rel = 2^-50`**（`XmErrBound` 的两个字段**各自**是上界：
 *      `abs` 界 `|真值 − 近似|`、`rel` 界 `|真值 − 近似| ≤ rel·|真值|`；
 *      调用方判定按 **D-22** 取宽松者 —— **有效上界 = max(abs, rel·|值|)**，
 *      03 篇 §3.1 ⇒ 两者取同一量级时仍然合法且更紧）。
 *      ⚠ **2026-10-24 订正（V-3 复核）**：原写「`XmErrBound` 的语义是
 *      `|真值 − 近似| ≤ abs + rel·|真值|`」—— 那是**加法式**，与 D-22 的 max 组合
 *      语义冲突 ⇒ 已改为 D-22 口径（同批订正 `include/XMath/Core/Precision.h`
 *      与 `include/XMath/Special/Bessel.h`）。
 *      真值为零时 `err.abs = 0`、`err.rel = 0`。
 *
 *      **R4 可判定性分两档（03 篇 §3.1 强制）**：**真值为零 ⇒ `XM_CERT_EXACT`**；
 *      **真值非零 ⇒ `XM_CERT_BOUNDED`**。**为什么零值可以报 EXACT**：本路径的
 *      **真值是精确有理数**（`XmI_EvalExact` 精确求值 ⇒ 常量子式 + 有理常量 +
 *      整次幂 ⇒ 结果是精确有理数），`v` 是**它的 f64 转换结果**；而 L0-Arith 的
 *      `XmRational_ToDouble` 契约明写「`v == 0` ⇒ `*out == 0.0`（**正零**）」
 *      （`include/XMath/Arith/Rational.h` 的 `@note`「可判定的契约」）⇒
 *      **转换零误差** ⇒ 真值恰为 0 时 f64 结果**就是**真值本身 ⇒ **可判定为
 *      精确** ⇒ 03 篇 §3.1「上界为 0 的充要条件是『可判定为精确』」要求的
 *      EXACT 是**事实陈述**，不是降级。
 *      **为什么这与 D-22 的组合语义不冲突**：03 篇 §3.1 的组合语义是「有效上界
 *      = max(abs, rel × |value|)」；零值时 `|value| = 0` ⇒ 有效上界恒为 0 ⇒
 *      「上界为 0 ⇒ 必须 EXACT」**强制** `cert = XM_CERT_EXACT` ⇒ 零值分支**不能**
 *      靠「把 rel 取非零」来规避。**非零值仍报 BOUNDED**：f64 结果不精确 ⇒ 不是
 *      EXACT；但本路径的界**可证** ⇒ 报 `XM_CERT_UNVERIFIED` 属于「谎称没底」。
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
 *  不变量: ① 成功 ⇒ cert == XM_CERT_EXACT（真值为零）或 XM_CERT_BOUNDED
 *              （真值非零），且 err.abs / err.rel 满足 03 篇 §3.1 的误差界公式；
 *              ② 失败路径不改写任何出参；③ 覆盖边界与
 *              `XmSym_EvaluateRational` 完全一致
 *  线程:   reentrant（无共享可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-23  rev1  初版（R7-WE：L2 符号代数对接层落地 —— f64 求值恒定拒绝）
 *      2026-10-23  rev2  **解除恒定拒绝**（R7-WE f64 波次）：L0-Arith 的
 *                         `XmRational_ToDouble` 已交卷验收 ⇒ 本入口接上该转换，
 *                         误差界按 R3 的推导给出，cert = XM_CERT_BOUNDED
 *      2026-10-24  rev3  **零值分支的 cert 订正**（28 篇 D-72 ③/④ 的上游订正，
 *                         负责人裁定）：真值为零 ⇒ `cert = XM_CERT_EXACT`
 *                         （`XmRational_ToDouble` 对零值零误差 ⇒ 可判定为精确；
 *                         03 篇 §3.1「上界为 0 ⇒ 必须 EXACT」）；真值非零 ⇒
 *                         仍为 `XM_CERT_BOUNDED`（R4）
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
    /* M3（2026-10-24）：`XmRational_ToDouble` **新增必填的 `err` 出参**（03 篇 §8
     * 范式 1）⇒ 这里传一个局部出参。
     * ⚠ 本文件**不**改用它的内容：L6-Symbolic 的误差界契约是**本层自己**的
     * 推导（盒式头 R3：`abs = |v|·2^-50`、`rel = 2^-50`）⇒ 换成转换层给的
     * `2^-51` 会**改动本层的公共契约**（跨路权）⇒ 只做**签名跟随**。 */
    XmErrBound convErr = {0.0, 0.0};
    st = XmRational_ToDouble(exact, &v, &convErr);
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
    /* 可判定性分两档（盒式头 R4）：**零值 ⇒ EXACT**（转换零误差 ⇒ 可判定为
     * 精确；且 03 篇 §3.1 的「上界为 0 ⇒ 必须 EXACT」**强制**这一档），
     * **非零值 ⇒ BOUNDED**（f64 结果不精确，但误差界可证）。 */
    *cert = (isZero != 0) ? XM_CERT_EXACT : XM_CERT_BOUNDED;
    return XM_OK;
}
