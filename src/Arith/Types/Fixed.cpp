/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Fixed.cpp
 *  模块:   arith（L0 精确与任意精度算术） / fixed（二进制定标数公共 API）
 *  职责:   XmFixed 句柄的公共 ABI 实现：小数位固定的定点数构造、溢出可检测的
 *          运算、比较与取整
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 值 = sign × units × 2^-fracBits，符号与幅值分开存**：`units` 恒为
 *      非负幅值、符号由 `sign` 承担 ⇒ 零的唯一表示是 `sign = 0` 且 `units = 0`，
 *      不存在 -0（04 篇 §2.1 的类型不变量在本层的直接落地）。
 *
 *      **R2 溢出必须可检测，且不饱和**：装不下时返回 XM_NUMERIC，而不是饱和到
 *      INT64_MAX（饱和会静默改变数学语义，调用方无从察觉；04 篇 §4.2 纪律 4）。
 *      幅值加法用「`ua > INT64_MAX - ub`」判定，幅值乘法用「`ua > INT64_MAX / ub`」
 *      判定——两者都**不需要 128 位类型**，也不需要先算后验。
 *
 *      **R3 比较必须精确，且不引入 128 位中间量**：小数位不同的两个定标数比较，
 *      直接缩放会溢出（units × 2^diff 可达 2^126）。故用「商 + 余数」分解：
 *      把 `ub` 写成 `q × 2^diff + r`（0 <= r < 2^diff），再与 `ua` 比较——
 *      全程只用移位与比较，无溢出、无舍入。
 *
 *      **R4 加减要求小数位相同，多法则精确提升**：两个定标数之积**精确地**是
 *      `fracBits_a + fracBits_b` 位小数的定点数，故乘法不需要舍入；加减若小数位
 *      不同则必须引入舍入，而本层不自带舍入模式（04 篇 §4.4 纪律 7 要求转换必须
 *      显式给舍入模式），故显式判 XM_BAD_PARAM，而不是悄悄按某个模式截断。
 *------------------------------------------------------------------------------
 *  依赖:   arith/fixed、core/mem、core/status、arith/internal/types
 *  导出:   XmFixed_Release、XmFixed_Copy、XmFixed_New、XmFixed_FromI64、
 *          XmFixed_FromUnits、XmFixed_Units、XmFixed_FracBits、XmFixed_Sign、
 *          XmFixed_IsZero、XmFixed_Add、XmFixed_Sub、XmFixed_Mul、XmFixed_Cmp、
 *          XmFixed_ToI64、XmFixed_MaxFracBits
 *  不变量: 产出的 Rep 恒满足 units >= 0、sign==0 ⇒ units==0；
 *          fracBits 创建后恒定；失败路径不改写任何出参
 *  线程:   confined（无全局可变状态；句柄由调用方独占）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-20  rev1  初版（W2-O202：L0-Arith 定标数公共 API）
 *============================================================================*/

#include "XMath/Arith/Fixed.h"

#include <stddef.h>
#include <stdint.h>

#include "XMath/Core/Mem.h"
#include "XMath/Core/Status.h"

#include "Arith/Internal/Types.hpp"

/// 定标数句柄的内部布局（公共头里是不透明声明；此处补全，**必须位于全局作用域**——
/// 公共头已用 `typedef struct XmFixedOpaque*` 声明过该名字，若在此处放进匿名
/// 命名空间，就会出现两个同名但无关的实体 ⇒ 引用处歧义）
struct XmFixedOpaque {
    xm::arith::XmFixedRep rep; ///< 符号 + 小数位 + 幅值单位数
};

namespace {

using xm::arith::XmFixedRep;

/// 分配一个归零的定标数句柄（失败返回 NULL）
XmFixedOpaque* AllocHandle()
{
    void* raw = nullptr;
    if (!XM_SUCCEEDED(XmMem_Alloc(sizeof(XmFixedOpaque), &raw))) {
        return nullptr;
    }
    XmFixedOpaque* handle = static_cast<XmFixedOpaque*>(raw);
    handle->rep.sign = 0;
    handle->rep.fracBits = 0;
    handle->rep.units = 0;
    return handle;
}

/// 释放定标数句柄（NULL 安全）
void FreeHandle(XmFixedOpaque* handle)
{
    if (handle == nullptr) {
        return;
    }
    XmMem_Free(handle);
}

/// 由符号与幅值组装定标数句柄
XmStatus Publish(int8_t sign, int32_t fracBits, int64_t units, XmFixed* out)
{
    XmFixedOpaque* handle = AllocHandle();
    if (handle == nullptr) {
        return XM_OOM;
    }
    handle->rep.sign = sign;
    handle->rep.fracBits = fracBits;
    handle->rep.units = units;
    *out = handle;
    return XM_OK;
}

/// 幅值加：out = ua + ub（溢出 ⇒ XM_NUMERIC，不饱和）
XmStatus AddUnits(uint64_t ua, uint64_t ub, int64_t* out)
{
    const uint64_t limit = static_cast<uint64_t>(INT64_MAX);
    if (ua > (limit - ub)) {
        return XM_NUMERIC; /* 溢出可检测：不做静默饱和 */
    }
    *out = static_cast<int64_t>(ua + ub);
    return XM_OK;
}

/// 幅值乘：out = ua × ub（溢出 ⇒ XM_NUMERIC，不饱和）
XmStatus MulUnits(uint64_t ua, uint64_t ub, int64_t* out)
{
    if (ub == 0ULL) {
        *out = 0;
        return XM_OK;
    }
    const uint64_t limit = static_cast<uint64_t>(INT64_MAX);
    if (ua > (limit / ub)) {
        return XM_NUMERIC;
    }
    *out = static_cast<int64_t>(ua * ub);
    return XM_OK;
}

/// 比较 `ua × 2^-fa` 与 `ub × 2^-fb`（要求 fa <= fb）；返回 -1 / 0 / +1
/// 商余分解：ub = q × 2^diff + r（0 <= r < 2^diff）⇒ 全程无溢出、无舍入
int32_t CmpScaled(uint64_t ua, int32_t fa, uint64_t ub, int32_t fb)
{
    const int32_t diff = fb - fa; /* 0..63（fa、fb 均 <= 63） */
    const uint64_t q = ub >> diff;
    const uint64_t mask = (diff == 0) ? 0ULL : ((1ULL << diff) - 1ULL);
    const uint64_t r = ub & mask;
    if (ua > q) {
        return 1;
    }
    if (ua < q) {
        return -1;
    }
    return (r == 0ULL) ? 0 : -1;
}

/// 两个定标数的精确比较
int32_t CmpFixed(const XmFixedOpaque* a, const XmFixedOpaque* b)
{
    if (a->rep.sign != b->rep.sign) {
        return (a->rep.sign < b->rep.sign) ? -1 : 1;
    }
    const uint64_t ua = static_cast<uint64_t>(a->rep.units);
    const uint64_t ub = static_cast<uint64_t>(b->rep.units);
    int32_t cmp = 0;
    if (a->rep.fracBits <= b->rep.fracBits) {
        cmp = CmpScaled(ua, a->rep.fracBits, ub, b->rep.fracBits);
    } else {
        cmp = -CmpScaled(ub, b->rep.fracBits, ua, a->rep.fracBits);
    }
    return (a->rep.sign >= 0) ? cmp : -cmp;
}

/// 加减的公共实现（op：0 = 加，1 = 减）
XmStatus AddSub(const XmFixedOpaque* a, const XmFixedOpaque* b, int32_t op, XmFixed* out)
{
    if (a->rep.fracBits != b->rep.fracBits) {
        return XM_BAD_PARAM; /* 小数位不同：本层不自带舍入模式（04 篇 §4.4 纪律 7） */
    }
    const uint64_t ua = static_cast<uint64_t>(a->rep.units);
    const uint64_t ub = static_cast<uint64_t>(b->rep.units);
    int64_t magnitude = 0;
    int8_t sign = 0;
    if (op == 0) { /* 加法：同号相加，异号相减 */
        if (a->rep.sign == b->rep.sign) {
            const XmStatus st = AddUnits(ua, ub, &magnitude);
            if (!XM_SUCCEEDED(st)) {
                return st;
            }
            sign = a->rep.sign;
        } else if (ua >= ub) {
            magnitude = static_cast<int64_t>(ua - ub);
            sign = a->rep.sign;
        } else {
            magnitude = static_cast<int64_t>(ub - ua);
            sign = b->rep.sign;
        }
    } else { /* 减法：相当于加上取反后的 b */
        const int8_t negSign = (b->rep.sign == 0) ? 0 : static_cast<int8_t>(-b->rep.sign);
        if (a->rep.sign == negSign) {
            const XmStatus st = AddUnits(ua, ub, &magnitude);
            if (!XM_SUCCEEDED(st)) {
                return st;
            }
            sign = a->rep.sign;
        } else if (ua >= ub) {
            magnitude = static_cast<int64_t>(ua - ub);
            sign = a->rep.sign;
        } else {
            magnitude = static_cast<int64_t>(ub - ua);
            sign = negSign;
        }
    }
    if (magnitude == 0) {
        sign = 0; /* 零的唯一表示：sign = 0 */
    }
    return Publish(sign, a->rep.fracBits, magnitude, out);
}

} /* namespace */

/* ── 生命周期 ───────────────────────────────────────────────────────────── */

XmStatus XmFixed_Release(XmFixed v)
{
    FreeHandle(static_cast<XmFixedOpaque*>(v));
    return XM_OK;
}

XmStatus XmFixed_Copy(const XmFixed v, XmFixed* out)
{
    if ((v == nullptr) || (out == nullptr)) {
        return XM_BAD_PARAM;
    }
    const XmFixedOpaque* src = static_cast<const XmFixedOpaque*>(v);
    return Publish(src->rep.sign, src->rep.fracBits, src->rep.units, out);
}

/* ── 构造 ───────────────────────────────────────────────────────────────── */

XmStatus XmFixed_New(int32_t frac_bits, XmFixed* out)
{
    if (out == nullptr) {
        return XM_BAD_PARAM;
    }
    if ((frac_bits < 0) || (frac_bits > xm::arith::kXmIFixedMaxFracBits)) {
        return XM_UNSUPPORTED; /* 超出本类型可表示范围（能力边界） */
    }
    return Publish(0, frac_bits, 0, out);
}

XmStatus XmFixed_FromI64(int64_t value, int32_t frac_bits, XmFixed* out)
{
    if (out == nullptr) {
        return XM_BAD_PARAM;
    }
    if ((frac_bits < 0) || (frac_bits > xm::arith::kXmIFixedMaxFracBits)) {
        return XM_UNSUPPORTED;
    }
    const uint64_t mag = (value < 0) ? (~static_cast<uint64_t>(value) + 1ULL)
                                     : static_cast<uint64_t>(value);
    const uint64_t limit = static_cast<uint64_t>(INT64_MAX) >> frac_bits;
    if (mag > limit) {
        return XM_NUMERIC; /* 缩放后装不下：溢出可检测 */
    }
    const int8_t sign = (value < 0) ? -1 : 1;
    return Publish(sign, frac_bits, static_cast<int64_t>(mag << frac_bits), out);
}

XmStatus XmFixed_FromUnits(int64_t units, int32_t frac_bits, XmFixed* out)
{
    if (out == nullptr) {
        return XM_BAD_PARAM;
    }
    if ((frac_bits < 0) || (frac_bits > xm::arith::kXmIFixedMaxFracBits)) {
        return XM_UNSUPPORTED;
    }
    const uint64_t mag = (units < 0) ? (~static_cast<uint64_t>(units) + 1ULL)
                                     : static_cast<uint64_t>(units);
    if (mag > static_cast<uint64_t>(INT64_MAX)) {
        /* |units| = 2^63（INT64_MIN）超出幅值上限（幅值非负且 <= 2^63-1）：
           静默取反会把值改掉，故判数值失效。 */
        return XM_NUMERIC;
    }
    const int8_t sign = (units < 0) ? -1 : 1;
    return Publish(sign, frac_bits, static_cast<int64_t>(mag), out);
}

/* ── 查询 ───────────────────────────────────────────────────────────────── */

XmStatus XmFixed_Units(const XmFixed v, int64_t* units)
{
    if ((v == nullptr) || (units == nullptr)) {
        return XM_BAD_PARAM;
    }
    const XmFixedOpaque* src = static_cast<const XmFixedOpaque*>(v);
    /* 返回**带符号**的原始单位数（= sign × 幅值）：与 XmFixed_FromUnits 互逆 */
    *units = (src->rep.sign < 0) ? -src->rep.units : src->rep.units;
    return XM_OK;
}

XmStatus XmFixed_FracBits(const XmFixed v, int32_t* frac_bits)
{
    if ((v == nullptr) || (frac_bits == nullptr)) {
        return XM_BAD_PARAM;
    }
    *frac_bits = static_cast<const XmFixedOpaque*>(v)->rep.fracBits;
    return XM_OK;
}

XmStatus XmFixed_Sign(const XmFixed v, int32_t* sign)
{
    if ((v == nullptr) || (sign == nullptr)) {
        return XM_BAD_PARAM;
    }
    *sign = static_cast<int32_t>(static_cast<const XmFixedOpaque*>(v)->rep.sign);
    return XM_OK;
}

XmStatus XmFixed_IsZero(const XmFixed v, int32_t* is_zero)
{
    if ((v == nullptr) || (is_zero == nullptr)) {
        return XM_BAD_PARAM;
    }
    *is_zero = (static_cast<const XmFixedOpaque*>(v)->rep.units == 0) ? 1 : 0;
    return XM_OK;
}

XmStatus XmFixed_MaxFracBits(int32_t* bits)
{
    if (bits == nullptr) {
        return XM_BAD_PARAM;
    }
    *bits = xm::arith::kXmIFixedMaxFracBits;
    return XM_OK;
}

/* ── 运算 ───────────────────────────────────────────────────────────────── */

XmStatus XmFixed_Add(const XmFixed a, const XmFixed b, XmFixed* out)
{
    if ((a == nullptr) || (b == nullptr) || (out == nullptr)) {
        return XM_BAD_PARAM;
    }
    return AddSub(static_cast<const XmFixedOpaque*>(a), static_cast<const XmFixedOpaque*>(b), 0,
                  out);
}

XmStatus XmFixed_Sub(const XmFixed a, const XmFixed b, XmFixed* out)
{
    if ((a == nullptr) || (b == nullptr) || (out == nullptr)) {
        return XM_BAD_PARAM;
    }
    return AddSub(static_cast<const XmFixedOpaque*>(a), static_cast<const XmFixedOpaque*>(b), 1,
                  out);
}

XmStatus XmFixed_Mul(const XmFixed a, const XmFixed b, XmFixed* out)
{
    if ((a == nullptr) || (b == nullptr) || (out == nullptr)) {
        return XM_BAD_PARAM;
    }
    const XmFixedOpaque* pa = static_cast<const XmFixedOpaque*>(a);
    const XmFixedOpaque* pb = static_cast<const XmFixedOpaque*>(b);
    const int32_t fracBits = pa->rep.fracBits + pb->rep.fracBits;
    if (fracBits > xm::arith::kXmIFixedMaxFracBits) {
        return XM_UNSUPPORTED; /* 结果的小数位数超出本类型可表示范围 */
    }
    int64_t magnitude = 0;
    const XmStatus st =
        MulUnits(static_cast<uint64_t>(pa->rep.units), static_cast<uint64_t>(pb->rep.units),
                 &magnitude);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    int8_t sign = static_cast<int8_t>(pa->rep.sign * pb->rep.sign);
    if (magnitude == 0) {
        sign = 0;
    }
    return Publish(sign, fracBits, magnitude, out);
}

XmStatus XmFixed_Cmp(const XmFixed a, const XmFixed b, int32_t* sign)
{
    if ((a == nullptr) || (b == nullptr) || (sign == nullptr)) {
        return XM_BAD_PARAM;
    }
    *sign = CmpFixed(static_cast<const XmFixedOpaque*>(a), static_cast<const XmFixedOpaque*>(b));
    return XM_OK;
}

XmStatus XmFixed_ToI64(const XmFixed v, int64_t* out)
{
    if ((v == nullptr) || (out == nullptr)) {
        return XM_BAD_PARAM;
    }
    const XmFixedOpaque* src = static_cast<const XmFixedOpaque*>(v);
    const uint64_t mag = static_cast<uint64_t>(src->rep.units) >> src->rep.fracBits;
    if (src->rep.sign < 0) {
        *out = -static_cast<int64_t>(mag);
        return XM_OK;
    }
    *out = static_cast<int64_t>(mag);
    return XM_OK;
}
