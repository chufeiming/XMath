/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   BigInt.cpp
 *  模块:   arith（L0 精确与任意精度算术） / bigint（任意精度整数公共 API）
 *  职责:   XmBigInt 句柄的公共 ABI 实现（生命周期、构造、四则、比较、幂、文本化）
 *          与 XmArith_* 定长整数的溢出契约
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 句柄只是「一个 Rep 的所有者」，复制必须显式**：`txt/XMath/04_L0精确与
 *      任意精度算术设计.md §2.4` 裁定公共面一律不透明句柄 + 显式释放，且**禁**
 *      memcpy 式值语义（尾数是可写资源）。故本文件的每个"产出句柄"的函数都走同
 *      一条路径：局部 Rep → 校验 → 移交给新句柄（所有权转移，不是指针复制）。
 *
 *      **R2 失败不写出参，且失败时局部 Rep 必须释放**：22 篇 §3.1 的两段式失败
 *      契约。中间产物若在失败路径上泄漏，ASan 会在 CI 里把它变成红——但更糟的是
 *      泄漏会掩盖"哪条路径失败了"。故每个失败分支都显式释放局部 Rep。
 *
 *      **R3 能力边界分两档，且必须可区分**：输入侧超界（表示能力边界）→
 *      XM_UNSUPPORTED；运算侧溢出（算得动但溢出）→ XM_NUMERIC（04 篇 §4.3 纪律 5
 *      第 5 条）。两者对调用方的处置动作不同（换后端 vs 改算法），混成一个码，
 *      调用方只能猜。
 *
 *      **R4 幂运算先做位数上界估计**：否则 `2^(2^32)` 这类请求会把库拖进近乎
 *      无限的长算。本构型的结果必须装得进 64 位，故先按 `|base| >= 2` 的位数下界
 *      判定，注定溢出即立刻返回 XM_NUMERIC（不浪费调用方的等待）。
 *------------------------------------------------------------------------------
 *  依赖:   arith/bigint、core/mem、core/status、arith/internal/types、
 *          arith/internal/checkedint
 *  导出:   XmBigInt_Release、XmBigInt_Copy、XmBigInt_FromI64、XmBigInt_FromU64、
 *          XmBigInt_FromStr、XmBigInt_Sign、XmBigInt_IsZero、XmBigInt_BitLength、
 *          XmBigInt_ToI64、XmBigInt_ToU64、XmBigInt_Add、XmBigInt_Sub、
 *          XmBigInt_Mul、XmBigInt_Div、XmBigInt_Mod、XmBigInt_Neg、XmBigInt_Abs、
 *          XmBigInt_Pow、XmBigInt_Cmp、XmBigInt_ToStr、XmBigInt_MaxBits、
 *          XmArith_AddI64、XmArith_SubI64、XmArith_MulI64、XmArith_DivI64
 *  不变量: 产出的 Rep 恒满足 sign==0 ⇒ nlimbs==0、nlimbs>0 ⇒ 最高字非零；
 *          失败路径不改写任何出参；XM_OVERFLOW 路径写入需求长度
 *  线程:   confined（无全局可变状态；句柄由调用方独占）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-20  rev1  初版（W2-O201：L0-Arith 任意精度整数公共 API）
 *============================================================================*/

#include "XMath/Arith/BigInt.h"

#include <stddef.h>
#include <stdint.h>

#include "XMath/Core/Mem.h"
#include "XMath/Core/Status.h"

#include "Arith/Internal/CheckedInt.hpp"
#include "Arith/Internal/Types.hpp"

namespace {

using xm::arith::XmBigIntRep;

/// 分配一个归零的整数句柄（失败返回 NULL）
XmBigIntOpaque* AllocHandle()
{
    void* raw = nullptr;
    if (!XM_SUCCEEDED(XmMem_Alloc(sizeof(XmBigIntOpaque), &raw))) {
        return nullptr;
    }
    XmBigIntOpaque* handle = static_cast<XmBigIntOpaque*>(raw);
    handle->rep = xm::arith::XmI_BigIntEmptyRep();
    return handle;
}

/// 释放整数句柄（NULL 安全）
void FreeHandle(XmBigIntOpaque* handle)
{
    if (handle == nullptr) {
        return;
    }
    xm::arith::XmI_BigIntReset(&handle->rep);
    XmMem_Free(handle);
}

/// 把局部 Rep 的所有权移交给新建的句柄并写出参
XmStatus Publish(XmBigIntRep* tmp, XmBigInt* out)
{
    const XmStatus st = xm::arith::XmI_BigIntMakeHandle(tmp, out);
    if (!XM_SUCCEEDED(st)) {
        xm::arith::XmI_BigIntReset(tmp); /* 失败不写：局部 Rep 仍归本函数所有 */
    }
    return st;
}

/// 幅值的十进制位数（digits 可为 NULL：只数位数）；失败返回 -1
int32_t DecimalDigits(const XmBigIntRep* mag, char* digits)
{
    if ((mag == nullptr) || (mag->nlimbs == 0)) {
        if (digits != nullptr) {
            digits[0] = '0'; /* 零的十进制表示是 "0"，不是空串 */
        }
        return 1;
    }
    XmBigIntRep cur = xm::arith::XmI_BigIntEmptyRep();
    XmBigIntRep ten = xm::arith::XmI_BigIntEmptyRep();
    XmBigIntRep quot = xm::arith::XmI_BigIntEmptyRep();
    XmBigIntRep rem = xm::arith::XmI_BigIntEmptyRep();
    XmStatus st = xm::arith::XmI_BigIntCopyRep(mag, &cur);
    if (!XM_SUCCEEDED(st)) {
        return -1;
    }
    st = xm::arith::XmI_BigIntSetU64(10ULL, 1, &ten);
    int32_t n = 0;
    while (XM_SUCCEEDED(st) && (cur.nlimbs != 0)) {
        st = xm::arith::XmI_BigIntDivModMag(&cur, &ten, &quot, &rem);
        if (!XM_SUCCEEDED(st)) {
            break;
        }
        if (digits != nullptr) {
            digits[n] = static_cast<char>('0' + static_cast<int32_t>(rem.limbs[0]));
        }
        ++n;
        xm::arith::XmI_BigIntReset(&cur);
        xm::arith::XmI_BigIntMove(&cur, &quot);
        xm::arith::XmI_BigIntReset(&rem);
    }
    xm::arith::XmI_BigIntReset(&cur);
    xm::arith::XmI_BigIntReset(&ten);
    xm::arith::XmI_BigIntReset(&quot);
    xm::arith::XmI_BigIntReset(&rem);
    return XM_SUCCEEDED(st) ? n : -1;
}

/// 字符转数字值（返回 -1 表示非法）
int32_t DigitValue(char c, int32_t base)
{
    int32_t v = -1;
    if ((c >= '0') && (c <= '9')) {
        v = static_cast<int32_t>(c) - static_cast<int32_t>('0');
    } else if ((c >= 'a') && (c <= 'z')) {
        v = static_cast<int32_t>(c) - static_cast<int32_t>('a') + 10;
    } else if ((c >= 'A') && (c <= 'Z')) {
        v = static_cast<int32_t>(c) - static_cast<int32_t>('A') + 10;
    }
    if ((v < 0) || (v >= base)) {
        return -1;
    }
    return v;
}

} /* namespace */

/* ── 生命周期 ───────────────────────────────────────────────────────────── */

XmStatus XmBigInt_Release(XmBigInt v)
{
    FreeHandle(static_cast<XmBigIntOpaque*>(v));
    return XM_OK;
}

XmStatus XmBigInt_Copy(const XmBigInt v, XmBigInt* out)
{
    if ((v == nullptr) || (out == nullptr)) {
        return XM_BAD_PARAM;
    }
    XmBigIntRep tmp = xm::arith::XmI_BigIntEmptyRep();
    const XmStatus st = xm::arith::XmI_BigIntCopyTo(&v->rep, &tmp);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    return Publish(&tmp, out);
}

/* ── 构造 ───────────────────────────────────────────────────────────────── */

XmStatus XmBigInt_FromI64(int64_t v, XmBigInt* out)
{
    if (out == nullptr) {
        return XM_BAD_PARAM;
    }
    const uint64_t mag = (v < 0) ? (~static_cast<uint64_t>(v) + 1ULL) : static_cast<uint64_t>(v);
    const int32_t sign = (v < 0) ? -1 : 1;
    XmBigIntRep tmp = xm::arith::XmI_BigIntEmptyRep();
    const XmStatus st = xm::arith::XmI_BigIntSetU64(mag, sign, &tmp);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    return Publish(&tmp, out);
}

XmStatus XmBigInt_FromU64(uint64_t v, XmBigInt* out)
{
    if (out == nullptr) {
        return XM_BAD_PARAM;
    }
    XmBigIntRep tmp = xm::arith::XmI_BigIntEmptyRep();
    const XmStatus st = xm::arith::XmI_BigIntSetU64(v, 1, &tmp);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    return Publish(&tmp, out);
}

XmStatus XmBigInt_FromStr(const char* s, int32_t base, XmBigInt* out)
{
    if ((s == nullptr) || (out == nullptr)) {
        return XM_BAD_PARAM;
    }
    if ((base < 2) || (base > 36)) {
        return XM_BAD_PARAM;
    }
    int32_t i = 0;
    int32_t sign = 1;
    if ((s[0] == '+') || (s[0] == '-')) {
        sign = (s[0] == '-') ? -1 : 1;
        i = 1;
    }
    if (s[i] == '\0') {
        return XM_DOMAIN; /* 只有符号没有数字：非法串 */
    }
    const uint64_t ubase = static_cast<uint64_t>(base);
    uint64_t mag = 0ULL;
    for (; s[i] != '\0'; ++i) {
        const int32_t digit = DigitValue(s[i], base);
        if (digit < 0) {
            return XM_DOMAIN; /* 非法数字字符 */
        }
        /* 幅值溢出检测：mag × base + digit 是否装得下 64 位（不依赖 128 位类型） */
        const uint64_t d = static_cast<uint64_t>(digit);
        if (mag > (UINT64_MAX - d) / ubase) {
            return XM_UNSUPPORTED; /* 超出本构型的表示能力边界（04 篇 §4.3） */
        }
        mag = (mag * ubase) + d;
    }
    XmBigIntRep tmp = xm::arith::XmI_BigIntEmptyRep();
    const XmStatus st = xm::arith::XmI_BigIntSetU64(mag, sign, &tmp);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    return Publish(&tmp, out);
}

/* ── 查询 ───────────────────────────────────────────────────────────────── */

XmStatus XmBigInt_Sign(const XmBigInt v, int32_t* sign)
{
    if ((v == nullptr) || (sign == nullptr)) {
        return XM_BAD_PARAM;
    }
    *sign = v->rep.sign;
    return XM_OK;
}

XmStatus XmBigInt_IsZero(const XmBigInt v, int32_t* is_zero)
{
    if ((v == nullptr) || (is_zero == nullptr)) {
        return XM_BAD_PARAM;
    }
    *is_zero = (v->rep.nlimbs == 0) ? 1 : 0;
    return XM_OK;
}

XmStatus XmBigInt_BitLength(const XmBigInt v, int32_t* bits)
{
    if ((v == nullptr) || (bits == nullptr)) {
        return XM_BAD_PARAM;
    }
    *bits = xm::arith::XmI_BigIntBitLength(&v->rep);
    return XM_OK;
}

XmStatus XmBigInt_ToI64(const XmBigInt v, int64_t* out)
{
    if ((v == nullptr) || (out == nullptr)) {
        return XM_BAD_PARAM;
    }
    const XmBigIntRep& rep = v->rep;
    if (rep.nlimbs == 0) {
        *out = 0;
        return XM_OK;
    }
    if (rep.nlimbs > 1) {
        return XM_NUMERIC; /* 转换溢出 */
    }
    const uint64_t mag = rep.limbs[0];
    if (rep.sign < 0) {
        if (mag > (static_cast<uint64_t>(INT64_MAX) + 1ULL)) {
            return XM_NUMERIC;
        }
        if (mag == (static_cast<uint64_t>(INT64_MAX) + 1ULL)) {
            *out = INT64_MIN;
            return XM_OK;
        }
        *out = -static_cast<int64_t>(mag);
        return XM_OK;
    }
    if (mag > static_cast<uint64_t>(INT64_MAX)) {
        return XM_NUMERIC;
    }
    *out = static_cast<int64_t>(mag);
    return XM_OK;
}

XmStatus XmBigInt_ToU64(const XmBigInt v, uint64_t* out)
{
    if ((v == nullptr) || (out == nullptr)) {
        return XM_BAD_PARAM;
    }
    const XmBigIntRep& rep = v->rep;
    if (rep.sign < 0) {
        return XM_NUMERIC; /* 负数没有 uint64 表示 */
    }
    if (rep.nlimbs > 1) {
        return XM_NUMERIC;
    }
    *out = (rep.nlimbs == 0) ? 0ULL : rep.limbs[0];
    return XM_OK;
}

XmStatus XmBigInt_MaxBits(int32_t* bits)
{
    if (bits == nullptr) {
        return XM_BAD_PARAM;
    }
    *bits = xm::arith::kXmIBigIntMaxBits;
    return XM_OK;
}

/* ── 算术 ───────────────────────────────────────────────────────────────── */

XmStatus XmBigInt_Add(const XmBigInt a, const XmBigInt b, XmBigInt* out)
{
    if ((a == nullptr) || (b == nullptr) || (out == nullptr)) {
        return XM_BAD_PARAM;
    }
    const XmBigIntRep& ra = a->rep;
    const XmBigIntRep& rb = b->rep;
    XmBigIntRep tmp = xm::arith::XmI_BigIntEmptyRep();
    XmStatus st = XM_OK;
    int32_t sign = 1;
    if (ra.sign == 0) {
        st = xm::arith::XmI_BigIntCopyTo(&rb, &tmp);
        sign = rb.sign;
    } else if (rb.sign == 0) {
        st = xm::arith::XmI_BigIntCopyTo(&ra, &tmp);
        sign = ra.sign;
    } else if (ra.sign == rb.sign) {
        st = xm::arith::XmI_BigIntAddMagTo(&ra, &rb, &tmp);
        sign = ra.sign;
    } else {
        const int32_t cmp = xm::arith::XmI_BigIntCmpMag(&ra, &rb);
        if (cmp >= 0) {
            st = xm::arith::XmI_BigIntSubMagTo(&ra, &rb, &tmp);
            sign = ra.sign;
        } else {
            st = xm::arith::XmI_BigIntSubMagTo(&rb, &ra, &tmp);
            sign = rb.sign;
        }
    }
    if (!XM_SUCCEEDED(st)) {
        xm::arith::XmI_BigIntReset(&tmp);
        return st;
    }
    xm::arith::XmI_BigIntSetSign(&tmp, sign);
    if (!xm::arith::XmI_BigIntFitsBuiltin(&tmp)) {
        xm::arith::XmI_BigIntReset(&tmp);
        return XM_NUMERIC; /* 算得动但溢出（04 篇 §4.3 纪律 5 第 5 条） */
    }
    return Publish(&tmp, out);
}

XmStatus XmBigInt_Sub(const XmBigInt a, const XmBigInt b, XmBigInt* out)
{
    if ((a == nullptr) || (b == nullptr) || (out == nullptr)) {
        return XM_BAD_PARAM;
    }
    const XmBigIntRep& ra = a->rep;
    const XmBigIntRep& rb = b->rep;
    XmBigIntRep tmp = xm::arith::XmI_BigIntEmptyRep();
    XmStatus st = XM_OK;
    int32_t sign = 1;
    if (rb.sign == 0) {
        st = xm::arith::XmI_BigIntCopyTo(&ra, &tmp);
        sign = ra.sign;
    } else if (ra.sign == 0) {
        st = xm::arith::XmI_BigIntCopyTo(&rb, &tmp);
        sign = -rb.sign;
    } else if (ra.sign == rb.sign) {
        const int32_t cmp = xm::arith::XmI_BigIntCmpMag(&ra, &rb);
        if (cmp >= 0) {
            st = xm::arith::XmI_BigIntSubMagTo(&ra, &rb, &tmp);
            sign = ra.sign;
        } else {
            st = xm::arith::XmI_BigIntSubMagTo(&rb, &ra, &tmp);
            sign = -ra.sign;
        }
    } else {
        st = xm::arith::XmI_BigIntAddMagTo(&ra, &rb, &tmp);
        sign = ra.sign;
    }
    if (!XM_SUCCEEDED(st)) {
        xm::arith::XmI_BigIntReset(&tmp);
        return st;
    }
    xm::arith::XmI_BigIntSetSign(&tmp, sign);
    if (!xm::arith::XmI_BigIntFitsBuiltin(&tmp)) {
        xm::arith::XmI_BigIntReset(&tmp);
        return XM_NUMERIC;
    }
    return Publish(&tmp, out);
}

XmStatus XmBigInt_Mul(const XmBigInt a, const XmBigInt b, XmBigInt* out)
{
    if ((a == nullptr) || (b == nullptr) || (out == nullptr)) {
        return XM_BAD_PARAM;
    }
    XmBigIntRep tmp = xm::arith::XmI_BigIntEmptyRep();
    const XmStatus st = xm::arith::XmI_BigIntMulMagTo(&a->rep, &b->rep, &tmp);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    xm::arith::XmI_BigIntSetSign(&tmp, a->rep.sign * b->rep.sign);
    if (!xm::arith::XmI_BigIntFitsBuiltin(&tmp)) {
        xm::arith::XmI_BigIntReset(&tmp);
        return XM_NUMERIC;
    }
    return Publish(&tmp, out);
}

XmStatus XmBigInt_Div(const XmBigInt a, const XmBigInt b, XmBigInt* out)
{
    if ((a == nullptr) || (b == nullptr) || (out == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (b->rep.sign == 0) {
        return XM_DOMAIN; /* 除零：值域外 */
    }
    XmBigIntRep quot = xm::arith::XmI_BigIntEmptyRep();
    XmBigIntRep rem = xm::arith::XmI_BigIntEmptyRep();
    const XmStatus st =
        xm::arith::XmI_BigIntDivModMag(&a->rep, &b->rep, &quot, &rem);
    xm::arith::XmI_BigIntReset(&rem);
    if (!XM_SUCCEEDED(st)) {
        xm::arith::XmI_BigIntReset(&quot);
        return st;
    }
    xm::arith::XmI_BigIntSetSign(&quot, a->rep.sign * b->rep.sign);
    if (!xm::arith::XmI_BigIntFitsBuiltin(&quot)) {
        xm::arith::XmI_BigIntReset(&quot);
        return XM_NUMERIC;
    }
    return Publish(&quot, out);
}

XmStatus XmBigInt_Mod(const XmBigInt a, const XmBigInt b, XmBigInt* out)
{
    if ((a == nullptr) || (b == nullptr) || (out == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (b->rep.sign == 0) {
        return XM_DOMAIN;
    }
    XmBigIntRep quot = xm::arith::XmI_BigIntEmptyRep();
    XmBigIntRep rem = xm::arith::XmI_BigIntEmptyRep();
    const XmStatus st =
        xm::arith::XmI_BigIntDivModMag(&a->rep, &b->rep, &quot, &rem);
    xm::arith::XmI_BigIntReset(&quot);
    if (!XM_SUCCEEDED(st)) {
        xm::arith::XmI_BigIntReset(&rem);
        return st;
    }
    xm::arith::XmI_BigIntSetSign(&rem, a->rep.sign); /* 向零截断：余数符号随被除数 */
    if (!xm::arith::XmI_BigIntFitsBuiltin(&rem)) {
        xm::arith::XmI_BigIntReset(&rem);
        return XM_NUMERIC;
    }
    return Publish(&rem, out);
}

XmStatus XmBigInt_Neg(const XmBigInt a, XmBigInt* out)
{
    if ((a == nullptr) || (out == nullptr)) {
        return XM_BAD_PARAM;
    }
    XmBigIntRep tmp = xm::arith::XmI_BigIntEmptyRep();
    const XmStatus st = xm::arith::XmI_BigIntCopyTo(&a->rep, &tmp);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    xm::arith::XmI_BigIntSetSign(&tmp, -tmp.sign);
    return Publish(&tmp, out);
}

XmStatus XmBigInt_Abs(const XmBigInt a, XmBigInt* out)
{
    if ((a == nullptr) || (out == nullptr)) {
        return XM_BAD_PARAM;
    }
    XmBigIntRep tmp = xm::arith::XmI_BigIntEmptyRep();
    const XmStatus st = xm::arith::XmI_BigIntCopyTo(&a->rep, &tmp);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    xm::arith::XmI_BigIntSetSign(&tmp, 1);
    return Publish(&tmp, out);
}

XmStatus XmBigInt_Pow(const XmBigInt a, uint32_t exp, XmBigInt* out)
{
    if ((a == nullptr) || (out == nullptr)) {
        return XM_BAD_PARAM;
    }
    const XmBigIntRep& ra = a->rep;
    if (exp == 0u) {
        return XmBigInt_FromI64(1, out);
    }
    if (ra.sign == 0) {
        return XmBigInt_FromI64(0, out);
    }
    const uint64_t mag = (ra.nlimbs > 0) ? ra.limbs[0] : 0ULL;
    if (mag == 1ULL) {
        const bool odd = ((exp % 2u) == 1u);
        return XmBigInt_FromI64((ra.sign < 0 && odd) ? -1 : 1, out);
    }
    /* 位数下界估计：|base| >= 2 ⇒ 结果至少 exp×(bl-1)+1 位（先判溢出，避免长算） */
    const int32_t bl = xm::arith::XmI_BigIntBitLength(&ra);
    const uint64_t estBits = (static_cast<uint64_t>(exp) * static_cast<uint64_t>(bl - 1)) + 1ULL;
    if (estBits > static_cast<uint64_t>(xm::arith::kXmIBigIntMaxBits)) {
        return XM_NUMERIC;
    }
    XmBigIntRep base = xm::arith::XmI_BigIntEmptyRep();
    XmBigIntRep result = xm::arith::XmI_BigIntEmptyRep();
    XmStatus st = xm::arith::XmI_BigIntCopyTo(&ra, &base);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    st = xm::arith::XmI_BigIntSetU64(1ULL, 1, &result);
    uint32_t e = exp;
    while (XM_SUCCEEDED(st) && (e > 0u)) {
        if ((e & 1u) != 0u) {
            st = xm::arith::XmI_BigIntMulMagTo(&result, &base, &result);
        }
        e >>= 1;
        if ((XM_SUCCEEDED(st)) && (e > 0u)) {
            st = xm::arith::XmI_BigIntMulMagTo(&base, &base, &base);
        }
    }
    xm::arith::XmI_BigIntReset(&base);
    if (!XM_SUCCEEDED(st)) {
        xm::arith::XmI_BigIntReset(&result);
        return st;
    }
    xm::arith::XmI_BigIntSetSign(&result, ((exp % 2u) == 1u) ? ra.sign : 1);
    if (!xm::arith::XmI_BigIntFitsBuiltin(&result)) {
        xm::arith::XmI_BigIntReset(&result);
        return XM_NUMERIC;
    }
    return Publish(&result, out);
}

XmStatus XmBigInt_Cmp(const XmBigInt a, const XmBigInt b, int32_t* sign)
{
    if ((a == nullptr) || (b == nullptr) || (sign == nullptr)) {
        return XM_BAD_PARAM;
    }
    const XmBigIntRep& ra = a->rep;
    const XmBigIntRep& rb = b->rep;
    if (ra.sign != rb.sign) {
        *sign = (ra.sign < rb.sign) ? -1 : 1;
        return XM_OK;
    }
    const int32_t cmp = xm::arith::XmI_BigIntCmpMag(&ra, &rb);
    *sign = (ra.sign >= 0) ? cmp : -cmp;
    return XM_OK;
}

/* ── 文本化（两段式）────────────────────────────────────────────────────── */

XmStatus XmBigInt_ToStr(const XmBigInt v, char* buf, size_t cap, size_t* len)
{
    if ((v == nullptr) || (len == nullptr)) {
        return XM_BAD_PARAM;
    }
    const XmBigIntRep& rep = v->rep;
    const int32_t ndigits = DecimalDigits(&rep, nullptr);
    if (ndigits < 0) {
        return XM_OOM;
    }
    const size_t signLen = (rep.sign < 0) ? 1u : 0u;
    const size_t need = signLen + static_cast<size_t>(ndigits);
    if (cap == 0u) {
        *len = need; /* 容量查询：只给需求长度，不写 '\0' */
        return XM_OK;
    }
    if (buf == nullptr) {
        return XM_BAD_PARAM;
    }
    if (cap < need) {
        *len = need; /* XM_OVERFLOW 必须写需求数（22 篇 §3.1） */
        return XM_OVERFLOW;
    }
    char* digits = nullptr;
    void* raw = nullptr;
    if (!XM_SUCCEEDED(XmMem_Alloc(static_cast<size_t>(ndigits), &raw))) {
        return XM_OOM;
    }
    digits = static_cast<char*>(raw);
    const int32_t got = DecimalDigits(&rep, digits);
    if (got != ndigits) {
        XmMem_Free(digits);
        return XM_OOM;
    }
    size_t pos = 0u;
    if (signLen == 1u) {
        buf[0] = '-';
        pos = 1u;
    }
    /* digits 是低位在前（十进制除法的自然顺序）⇒ 写入时按高位在前反排 */
    for (int32_t i = 0; i < ndigits; ++i) {
        buf[pos + static_cast<size_t>(ndigits - 1 - i)] = digits[i];
    }
    XmMem_Free(digits);
    *len = need;
    return XM_OK;
}

/* ── 定长整数：溢出即失败，绝不静默回绕 ───────────────────────────────── */

XmStatus XmArith_AddI64(int64_t a, int64_t b, int64_t* out)
{
    if (out == nullptr) {
        return XM_BAD_PARAM;
    }
    int64_t c = 0;
    if (xm::arith::XmI_AddOverflow(a, b, &c)) {
        return XM_NUMERIC; /* 溢出：出参保持调用前的哨兵值不变 */
    }
    *out = c;
    return XM_OK;
}

XmStatus XmArith_SubI64(int64_t a, int64_t b, int64_t* out)
{
    if (out == nullptr) {
        return XM_BAD_PARAM;
    }
    int64_t c = 0;
    if (xm::arith::XmI_SubOverflow(a, b, &c)) {
        return XM_NUMERIC;
    }
    *out = c;
    return XM_OK;
}

XmStatus XmArith_MulI64(int64_t a, int64_t b, int64_t* out)
{
    if (out == nullptr) {
        return XM_BAD_PARAM;
    }
    int64_t c = 0;
    if (xm::arith::XmI_MulOverflow(a, b, &c)) {
        return XM_NUMERIC;
    }
    *out = c;
    return XM_OK;
}

XmStatus XmArith_DivI64(int64_t a, int64_t b, int64_t* out)
{
    if (out == nullptr) {
        return XM_BAD_PARAM;
    }
    if (b == 0) {
        return XM_DOMAIN; /* 值域外，不是数值失效 */
    }
    if ((a == INT64_MIN) && (b == -1)) {
        return XM_NUMERIC; /* 商 2^63 超出 int64（该除法本身是未定义行为，必须先挡） */
    }
    *out = a / b;
    return XM_OK;
}

namespace xm {
namespace arith {

XmStatus XmI_BigIntMakeHandle(XmBigIntRep* rep, XmBigInt* out)
{
    if ((rep == nullptr) || (out == nullptr)) {
        return XM_BAD_PARAM;
    }
    XmBigIntOpaque* handle = AllocHandle();
    if (handle == nullptr) {
        return XM_OOM;
    }
    XmI_BigIntMove(&handle->rep, rep);
    *out = handle;
    return XM_OK;
}

} /* namespace arith */
} /* namespace xm */
