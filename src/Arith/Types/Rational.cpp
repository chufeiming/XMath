/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Rational.cpp
 *  模块:   arith（L0 精确与任意精度算术） / rational（有理数公共 API）
 *  职责:   XmRational 句柄的公共 ABI 实现：构造（恒约分、分母恒正）、四则、
 *          比较、文本化
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 约分与分母取正在构造点强制，且运算返回前再次执行**：04 篇 §4.4 纪律 9
 *      ——"不存在『拿到一个未约分的有理数』这种状态"。故每个产出有理数的路径都
 *      走同一个 `Reduce` 出口，不给调用方留下"未约分中间态"的口子。
 *
 *      **R2 先取正再约分**：分母为负时必须**同时**翻转分子符号。若先约分后取正，
 *      `6/-4` 这类输入会漏掉一次符号翻转 ⇒ 得到的值符号相反。故顺序固定为
 *      「统一符号 → 规约 → 校验能力边界」。
 *
 *      **R3 运算走精确整数域，绝不经过浮点**：通分用交叉相乘（a*d、c*b），
 *      比较同样用交叉相乘。浮点比较在分子分母很大时会给出错误序，而有理数的
 *      序是**可判定**的精确量，用浮点去判等于把可判定性换成不可判定。
 *
 *      **R4 中间量不受 64 位边界约束，只有结果受约束**：交叉相乘的中间积可能
 *      远超 64 位（引擎是多字的），但**规约后**的分子分母才受能力边界约束。
 *      这个区分很重要：若中间量也被限制，则 `1/3 + 1/6` 这类本应可算的式子会
 *      失败。
 *
 *      **R5 有理数的能力边界与整数**刻意分开**（台账 A-049 的连带面）：整数已
 *      放宽到 65536 位，但有理数的内核是**欧几里得规约**，其步数随位数增长 ⇒
 *      分子/分母仍限 64 位（`kXmIRationalMaxBits`），且构造入口的**输入**幅值
 *      限两个 64 位字（`kXmIRationalMaxInputLimbs`）。把两者写成同一个常量就是
 *      谎称能力（04 篇 §4.3 纪律 6）。
 *
 *      **R6 有理数 → double 走「精确缩放的长除法」，不走 `double(num)/double(den)`**：
 *      朴素做法把分子分母**各自**舍入到 double 再相除 ⇒ **两次舍入** ⇒ 结果可能
 *      与正确舍入差 1 ulp（实测：`1/(2^53+1)` 朴素给 `0x3CA0000000000000`，正确
 *      舍入给 `0x3C9FFFFFFFFFFFFF`）。且朴素做法在分母极大时会**溢出成 inf** ⇒
 *      商变成 0 或 NaN ⇒ 结果完全错误。故本实现把分子分母**各自规格化**（左移到
 *      bit 63）后做**精确的二进制长除法**，用**精确余数**与分母比较来判定「超过
 *      半 ulp / 恰在半 ulp / 不到半 ulp」⇒ 就近取偶 ⇒ 结果是**正确舍入**的
 *      double。全程只用 `uint64_t` ⇒ **零分配、零浮点中间量**（03 篇 §6 位级可复现）。
 *------------------------------------------------------------------------------
 *  依赖:   arith/rational、arith/bigint、core/mem、core/status、arith/internal/types
 *  导出:   XmRational_Release、XmRational_Copy、XmRational_FromInts、
 *          XmRational_FromBigInts、XmRational_NumDen、XmRational_Sign、
 *          XmRational_IsZero、XmRational_Add、XmRational_Sub、XmRational_Mul、
 *          XmRational_Div、XmRational_Neg、XmRational_Abs、XmRational_Cmp、
 *          XmRational_ToStr、XmRational_FromStr、XmRational_MaxBits、
 *          XmRational_ToDouble
 *  不变量: 产出的有理数恒满足 gcd(|分子|, 分母) == 1、分母 > 0；
 *          零的分子为 0、分母为 1；失败路径不改写任何出参
 *  线程:   confined（无全局可变状态；句柄由调用方独占）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-20  rev1  初版（W2-O203：L0-Arith 有理数公共 API）
 *      2026-10-22  rev2  能力边界与整数解耦（台账 A-049）：分子/分母仍限 64 位，
 *                    但改由专用常量承载，并加构造入口的输入侧工作量上界
 *      2026-10-23  rev3  新增 `XmRational_ToDouble`：精确缩放的二进制长除法
 *                    （分子分母各自规格化 + 精确余数比较 + 就近取偶）⇒ **正确舍入**；
 *                    **零分配**（只读分子分母 ⇒ 无 XM_OOM 路径）
 *      2026-10-24  rev4  M1/M2/M3 整改：`XmRational_ToDouble` **加 `XmErrBound`
 *                    出参**（03 篇 §8 范式 1：近似值入口必须带；**必填**，NULL ⇒
 *                    `XM_BAD_PARAM`）；误差界**机器化** rev3 已承诺的上界
 *                    （零 ⇒ `{0,0}`；非零 ⇒ `{2^-50·|*out|, 2^-51}`）
 *      2026-10-25  rev5  W-N6c：整改 `XmRational_ToStr` 的**失败路径写出参**违规
 *                    （26 篇 A-171 的 L0 一条）：原实现把调用方的 `buf` 直接交给
 *                    下层 `XmBigInt_ToStr` 写（P3）且「先写分子 + '/'、再写分母」
 *                    （P2）⇒ 分母十进制转换分配失败（`XM_OOM`）时调用方的 `buf`
 *                    已留下半截文本 ⇒ 改为**内部工作区算完 → 最后一次性提交**
 *                    （22 篇 §3.1）。**公共签名与 ABI 零漂移**（只改实现）
 *============================================================================*/

#include "XMath/Arith/Rational.h"

#include <stddef.h>
#include <stdint.h>
#include <bit>
#include <cstring>

#include "XMath/Core/Mem.h"
#include "XMath/Core/Status.h"

#include "Arith/Internal/ArithNum.hpp"
#include "Arith/Internal/Types.hpp"

/// 有理数句柄的内部布局（公共头里是不透明声明；**必须位于全局作用域**——公共头
/// 已用 `typedef struct XmRationalOpaque*` 声明过该名字，若放进匿名命名空间，
/// 就会出现两个同名但无关的实体 ⇒ 引用处歧义）
struct XmRationalOpaque {
    xm::arith::XmRationalRep rep; ///< 分子 + 分母（分母恒正、互素）
};

namespace {

using xm::arith::XmBigIntRep;
using xm::arith::XmRationalRep;

/// 分配一个归零的有理数句柄（失败返回 NULL）
XmRationalOpaque* AllocHandle()
{
    void* raw = nullptr;
    if (!XM_SUCCEEDED(XmMem_Alloc(sizeof(XmRationalOpaque), &raw))) {
        return nullptr;
    }
    XmRationalOpaque* handle = static_cast<XmRationalOpaque*>(raw);
    handle->rep.num = xm::arith::XmI_BigIntEmptyRep();
    handle->rep.den = xm::arith::XmI_BigIntEmptyRep();
    return handle;
}

/// 释放有理数句柄（NULL 安全）
void FreeHandle(XmRationalOpaque* handle)
{
    if (handle == nullptr) {
        return;
    }
    xm::arith::XmI_BigIntReset(&handle->rep.num);
    xm::arith::XmI_BigIntReset(&handle->rep.den);
    XmMem_Free(handle);
}

/// 有符号比较：-1 / 0 / +1（符号不同直接比符号；同号比幅值）
int32_t CmpSigned(const XmBigIntRep* a, const XmBigIntRep* b)
{
    if (a->sign != b->sign) {
        return (a->sign < b->sign) ? -1 : 1;
    }
    const int32_t cmp = xm::arith::XmI_BigIntCmpMag(a, b);
    return (a->sign >= 0) ? cmp : -cmp;
}

/// 有符号加法：dst = a + b
XmStatus AddSigned(const XmBigIntRep* a, const XmBigIntRep* b, XmBigIntRep* dst)
{
    if (a->sign == 0) {
        return xm::arith::XmI_BigIntCopyTo(b, dst);
    }
    if (b->sign == 0) {
        return xm::arith::XmI_BigIntCopyTo(a, dst);
    }
    if (a->sign == b->sign) {
        const XmStatus st = xm::arith::XmI_BigIntAddMagTo(a, b, dst);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        xm::arith::XmI_BigIntSetSign(dst, a->sign);
        return XM_OK;
    }
    const int32_t cmp = xm::arith::XmI_BigIntCmpMag(a, b);
    if (cmp >= 0) {
        const XmStatus st = xm::arith::XmI_BigIntSubMagTo(a, b, dst);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        xm::arith::XmI_BigIntSetSign(dst, a->sign);
        return XM_OK;
    }
    const XmStatus st = xm::arith::XmI_BigIntSubMagTo(b, a, dst);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    xm::arith::XmI_BigIntSetSign(dst, b->sign);
    return XM_OK;
}

/// 有符号乘法：dst = a × b
XmStatus MulSigned(const XmBigIntRep* a, const XmBigIntRep* b, XmBigIntRep* dst)
{
    const XmStatus st = xm::arith::XmI_BigIntMulMagTo(a, b, dst);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    xm::arith::XmI_BigIntSetSign(dst, a->sign * b->sign);
    return XM_OK;
}

/// 规约：分母取正 + 约分（分母为零 ⇒ XM_DOMAIN；超出能力边界 ⇒ XM_UNSUPPORTED）
XmStatus Reduce(XmBigIntRep* num, XmBigIntRep* den)
{
    if (den->sign == 0) {
        return XM_DOMAIN;
    }
    if (den->sign < 0) { /* 先统一符号：分母负则同时翻转分子 */
        xm::arith::XmI_BigIntSetSign(num, -num->sign);
        xm::arith::XmI_BigIntSetSign(den, 1);
    }
    if (num->sign == 0) { /* 零的规范形：0/1 */
        const XmStatus st = xm::arith::XmI_BigIntSetU64(1ULL, 1, den);
        return st;
    }
    XmBigIntRep gcd = xm::arith::XmI_BigIntEmptyRep();
    XmStatus st = xm::arith::XmI_BigIntGcdMag(num, den, &gcd);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    if (gcd.nlimbs == 1 && (gcd.limbs[0] == 1ULL)) { /* 已互素 */
        xm::arith::XmI_BigIntReset(&gcd);
    } else {
        const int32_t numSign = num->sign;
        const int32_t denSign = den->sign;
        st = xm::arith::XmI_BigIntDivMagTo(num, &gcd, num);
        if (XM_SUCCEEDED(st)) {
            st = xm::arith::XmI_BigIntDivMagTo(den, &gcd, den);
        }
        xm::arith::XmI_BigIntReset(&gcd);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        xm::arith::XmI_BigIntSetSign(num, numSign);
        xm::arith::XmI_BigIntSetSign(den, denSign);
    }
    if (!xm::arith::XmI_BigIntFitsSingleLimb(num) || !xm::arith::XmI_BigIntFitsSingleLimb(den)) {
        return XM_UNSUPPORTED; /* 规约后仍超界：表示能力边界（04 篇 §4.3） */
    }
    return XM_OK;
}

/// 由 num/den 组装有理数句柄（内部已规约）
XmStatus Publish(XmBigIntRep* num, XmBigIntRep* den, XmRational* out)
{
    XmRationalOpaque* handle = AllocHandle();
    if (handle == nullptr) {
        xm::arith::XmI_BigIntReset(num);
        xm::arith::XmI_BigIntReset(den);
        return XM_OOM;
    }
    xm::arith::XmI_BigIntMove(&handle->rep.num, num);
    xm::arith::XmI_BigIntMove(&handle->rep.den, den);
    *out = handle;
    return XM_OK;
}

/// 通用二元运算：dst_num/dst_den = a_num/a_den ⊕ b_num/b_den
XmStatus BinaryOp(const XmRationalOpaque* a, const XmRationalOpaque* b, int32_t op,
                   XmRational* out)
{
    XmBigIntRep num = xm::arith::XmI_BigIntEmptyRep();
    XmBigIntRep den = xm::arith::XmI_BigIntEmptyRep();
    XmBigIntRep ad = xm::arith::XmI_BigIntEmptyRep();
    XmBigIntRep cb = xm::arith::XmI_BigIntEmptyRep();
    XmStatus st = xm::arith::XmI_BigIntMulMagTo(&a->rep.num, &b->rep.den, &ad);
    if (XM_SUCCEEDED(st)) {
        st = xm::arith::XmI_BigIntMulMagTo(&b->rep.num, &a->rep.den, &cb);
    }
    if (XM_SUCCEEDED(st)) {
        st = xm::arith::XmI_BigIntMulMagTo(&a->rep.den, &b->rep.den, &den);
    }
    if (XM_SUCCEEDED(st)) {
        xm::arith::XmI_BigIntSetSign(&ad, a->rep.num.sign * b->rep.den.sign);
        xm::arith::XmI_BigIntSetSign(&cb, b->rep.num.sign * a->rep.den.sign);
        if (op == 0) { /* 加法 */
            st = AddSigned(&ad, &cb, &num);
        } else { /* 减法 */
            XmBigIntRep negCb = xm::arith::XmI_BigIntEmptyRep();
            st = xm::arith::XmI_BigIntCopyTo(&cb, &negCb);
            if (XM_SUCCEEDED(st)) {
                xm::arith::XmI_BigIntSetSign(&negCb, -negCb.sign);
                st = AddSigned(&ad, &negCb, &num);
            }
            xm::arith::XmI_BigIntReset(&negCb);
        }
    }
    xm::arith::XmI_BigIntReset(&ad);
    xm::arith::XmI_BigIntReset(&cb);
    if (!XM_SUCCEEDED(st)) {
        xm::arith::XmI_BigIntReset(&num);
        xm::arith::XmI_BigIntReset(&den);
        return st;
    }
    st = Reduce(&num, &den);
    if (!XM_SUCCEEDED(st)) {
        xm::arith::XmI_BigIntReset(&num);
        xm::arith::XmI_BigIntReset(&den);
        return st;
    }
    return Publish(&num, &den, out);
}

/* ── 转换底座：64 位无符号整数上的二进制长除法（正确舍入的商）──────────── */

/**
 * 二进制长除法的一步：把余数左移一位并吃进一个位，吐出**一位**商。
 * @param[in]  rem     当前余数（**不变量**：恒 < divisor）
 * @param[in]  bit     吃进的位（0 或 1）
 * @param[in]  divisor 除数（恒 > 0）
 * @param[out] outRem  新的余数（恒 < divisor）
 * @return 商的这一位（0 或 1）
 * @note **为什么不用 `rem*2 + bit` 直接算**：`rem` 可能接近 2^64 ⇒ `rem*2` 溢出。
 *       故把溢出位单独取出（`carry`）：真实值是 `carry·2^64 + low`。
 *       因为 `rem < divisor` ⇒ `carry·2^64 + low < 2·divisor` ⇒ 减去 divisor 后
 *       **仍 < divisor < 2^64** ⇒ 模 2^64 的减法给出的就是正确的新余数。
 * @note 全程只用 `uint64_t` ⇒ **零分配、零浮点中间量**（03 篇 §6 位级可复现）。
 */
uint64_t DivStep(uint64_t rem, uint64_t bit, uint64_t divisor, uint64_t* outRem)
{
    const uint64_t carry = (rem >> 63) & 1ULL; /* rem*2 的溢出位 */
    const uint64_t low = (rem << 1) | bit;     /* rem*2+bit 的低 64 位 */
    uint64_t qbit = 0ULL;
    uint64_t next = low;
    if ((carry != 0ULL) || (low >= divisor)) {
        qbit = 1ULL;
        next -= divisor; /* 模 2^64 的减法；由上面的不变量保证结果 < divisor */
    }
    *outRem = next;
    return qbit;
}

} /* namespace */

/* ── 生命周期 ───────────────────────────────────────────────────────────── */

XmStatus XmRational_Release(XmRational v)
{
    FreeHandle(static_cast<XmRationalOpaque*>(v));
    return XM_OK;
}

XmStatus XmRational_Copy(const XmRational v, XmRational* out)
{
    if ((v == nullptr) || (out == nullptr)) {
        return XM_BAD_PARAM;
    }
    XmBigIntRep num = xm::arith::XmI_BigIntEmptyRep();
    XmBigIntRep den = xm::arith::XmI_BigIntEmptyRep();
    XmStatus st = xm::arith::XmI_BigIntCopyTo(&v->rep.num, &num);
    if (XM_SUCCEEDED(st)) {
        st = xm::arith::XmI_BigIntCopyTo(&v->rep.den, &den);
    }
    if (!XM_SUCCEEDED(st)) {
        xm::arith::XmI_BigIntReset(&num);
        xm::arith::XmI_BigIntReset(&den);
        return st;
    }
    return Publish(&num, &den, out);
}

/* ── 构造 ───────────────────────────────────────────────────────────────── */

XmStatus XmRational_FromInts(int64_t num, int64_t den, XmRational* out)
{
    if (out == nullptr) {
        return XM_BAD_PARAM;
    }
    if (den == 0) {
        return XM_DOMAIN; /* 分母为零：值域外 */
    }
    const uint64_t numMag = (num < 0) ? (~static_cast<uint64_t>(num) + 1ULL) : static_cast<uint64_t>(num);
    const uint64_t denMag = (den < 0) ? (~static_cast<uint64_t>(den) + 1ULL) : static_cast<uint64_t>(den);
    const int32_t numSign = (num < 0) ? -1 : 1;
    const int32_t denSign = (den < 0) ? -1 : 1;
    XmBigIntRep numRep = xm::arith::XmI_BigIntEmptyRep();
    XmBigIntRep denRep = xm::arith::XmI_BigIntEmptyRep();
    XmStatus st = xm::arith::XmI_BigIntSetU64(numMag, numSign, &numRep);
    if (XM_SUCCEEDED(st)) {
        st = xm::arith::XmI_BigIntSetU64(denMag, denSign, &denRep);
    }
    if (!XM_SUCCEEDED(st)) {
        xm::arith::XmI_BigIntReset(&numRep);
        xm::arith::XmI_BigIntReset(&denRep);
        return st;
    }
    st = Reduce(&numRep, &denRep);
    if (!XM_SUCCEEDED(st)) {
        xm::arith::XmI_BigIntReset(&numRep);
        xm::arith::XmI_BigIntReset(&denRep);
        return st;
    }
    return Publish(&numRep, &denRep, out);
}

XmStatus XmRational_FromBigInts(const XmBigInt num, const XmBigInt den, XmRational* out)
{
    if ((num == nullptr) || (den == nullptr) || (out == nullptr)) {
        return XM_BAD_PARAM;
    }
    const XmBigIntRep* numRep = &static_cast<XmBigIntOpaque*>(num)->rep;
    const XmBigIntRep* denRep = &static_cast<XmBigIntOpaque*>(den)->rep;
    if (denRep->sign == 0) {
        return XM_DOMAIN;
    }
    /* 输入侧的工作量上界：欧几里得规约的**步数随输入位数增长**（04 篇 §4.3
       纪律 6 的能力边界纪律）。分子/分母各自的幅值超过两个 64 位字时，规约
       的代价不可预知 ⇒ 按能力边界拒绝（可判定、不挂死）。
       ⚠ 这条上界**只约束输入**，不约束结果：规约后的分子/分母仍按
       `XmI_BigIntFitsSingleLimb`（64 位）判定（见 `Reduce`）。 */
    if ((numRep->nlimbs > xm::arith::kXmIRationalMaxInputLimbs) ||
        (denRep->nlimbs > xm::arith::kXmIRationalMaxInputLimbs)) {
        return XM_UNSUPPORTED;
    }
    XmBigIntRep numCopy = xm::arith::XmI_BigIntEmptyRep();
    XmBigIntRep denCopy = xm::arith::XmI_BigIntEmptyRep();
    XmStatus st = xm::arith::XmI_BigIntCopyTo(numRep, &numCopy);
    if (XM_SUCCEEDED(st)) {
        st = xm::arith::XmI_BigIntCopyTo(denRep, &denCopy);
    }
    if (!XM_SUCCEEDED(st)) {
        xm::arith::XmI_BigIntReset(&numCopy);
        xm::arith::XmI_BigIntReset(&denCopy);
        return st;
    }
    st = Reduce(&numCopy, &denCopy);
    if (!XM_SUCCEEDED(st)) {
        xm::arith::XmI_BigIntReset(&numCopy);
        xm::arith::XmI_BigIntReset(&denCopy);
        return st;
    }
    return Publish(&numCopy, &denCopy, out);
}

/* ── 查询 ───────────────────────────────────────────────────────────────── */

XmStatus XmRational_NumDen(const XmRational v, XmBigInt* num, XmBigInt* den)
{
    if ((v == nullptr) || (num == nullptr) || (den == nullptr)) {
        return XM_BAD_PARAM;
    }
    XmBigIntRep numCopy = xm::arith::XmI_BigIntEmptyRep();
    XmBigIntRep denCopy = xm::arith::XmI_BigIntEmptyRep();
    XmStatus st = xm::arith::XmI_BigIntCopyTo(&v->rep.num, &numCopy);
    if (XM_SUCCEEDED(st)) {
        st = xm::arith::XmI_BigIntCopyTo(&v->rep.den, &denCopy);
    }
    if (!XM_SUCCEEDED(st)) {
        xm::arith::XmI_BigIntReset(&numCopy);
        xm::arith::XmI_BigIntReset(&denCopy);
        return st;
    }
    st = xm::arith::XmI_BigIntMakeHandle(&numCopy, num);
    if (!XM_SUCCEEDED(st)) {
        xm::arith::XmI_BigIntReset(&numCopy);
        xm::arith::XmI_BigIntReset(&denCopy);
        return st;
    }
    st = xm::arith::XmI_BigIntMakeHandle(&denCopy, den);
    if (!XM_SUCCEEDED(st)) {
        xm::arith::XmI_BigIntReset(&denCopy);
        XmBigInt_Release(*num);
        return st;
    }
    return XM_OK;
}

XmStatus XmRational_Sign(const XmRational v, int32_t* sign)
{
    if ((v == nullptr) || (sign == nullptr)) {
        return XM_BAD_PARAM;
    }
    *sign = v->rep.num.sign;
    return XM_OK;
}

XmStatus XmRational_IsZero(const XmRational v, int32_t* is_zero)
{
    if ((v == nullptr) || (is_zero == nullptr)) {
        return XM_BAD_PARAM;
    }
    *is_zero = (v->rep.num.sign == 0) ? 1 : 0;
    return XM_OK;
}

XmStatus XmRational_MaxBits(int32_t* bits)
{
    if (bits == nullptr) {
        return XM_BAD_PARAM;
    }
    *bits = xm::arith::kXmIRationalMaxBits;
    return XM_OK;
}

/* ── 算术 ───────────────────────────────────────────────────────────────── */

XmStatus XmRational_Add(const XmRational a, const XmRational b, XmRational* out)
{
    if ((a == nullptr) || (b == nullptr) || (out == nullptr)) {
        return XM_BAD_PARAM;
    }
    return BinaryOp(static_cast<const XmRationalOpaque*>(a), static_cast<const XmRationalOpaque*>(b),
                    0, out);
}

XmStatus XmRational_Sub(const XmRational a, const XmRational b, XmRational* out)
{
    if ((a == nullptr) || (b == nullptr) || (out == nullptr)) {
        return XM_BAD_PARAM;
    }
    return BinaryOp(static_cast<const XmRationalOpaque*>(a), static_cast<const XmRationalOpaque*>(b),
                    1, out);
}

XmStatus XmRational_Mul(const XmRational a, const XmRational b, XmRational* out)
{
    if ((a == nullptr) || (b == nullptr) || (out == nullptr)) {
        return XM_BAD_PARAM;
    }
    const XmRationalOpaque* pa = static_cast<const XmRationalOpaque*>(a);
    const XmRationalOpaque* pb = static_cast<const XmRationalOpaque*>(b);
    XmBigIntRep num = xm::arith::XmI_BigIntEmptyRep();
    XmBigIntRep den = xm::arith::XmI_BigIntEmptyRep();
    XmStatus st = MulSigned(&pa->rep.num, &pb->rep.num, &num);
    if (XM_SUCCEEDED(st)) {
        st = MulSigned(&pa->rep.den, &pb->rep.den, &den);
    }
    if (!XM_SUCCEEDED(st)) {
        xm::arith::XmI_BigIntReset(&num);
        xm::arith::XmI_BigIntReset(&den);
        return st;
    }
    st = Reduce(&num, &den);
    if (!XM_SUCCEEDED(st)) {
        xm::arith::XmI_BigIntReset(&num);
        xm::arith::XmI_BigIntReset(&den);
        return st;
    }
    return Publish(&num, &den, out);
}

XmStatus XmRational_Div(const XmRational a, const XmRational b, XmRational* out)
{
    if ((a == nullptr) || (b == nullptr) || (out == nullptr)) {
        return XM_BAD_PARAM;
    }
    const XmRationalOpaque* pa = static_cast<const XmRationalOpaque*>(a);
    const XmRationalOpaque* pb = static_cast<const XmRationalOpaque*>(b);
    if (pb->rep.num.sign == 0) {
        return XM_DOMAIN; /* 除以零：值域外 */
    }
    XmBigIntRep num = xm::arith::XmI_BigIntEmptyRep();
    XmBigIntRep den = xm::arith::XmI_BigIntEmptyRep();
    XmStatus st = MulSigned(&pa->rep.num, &pb->rep.den, &num);
    if (XM_SUCCEEDED(st)) {
        st = MulSigned(&pa->rep.den, &pb->rep.num, &den);
    }
    if (!XM_SUCCEEDED(st)) {
        xm::arith::XmI_BigIntReset(&num);
        xm::arith::XmI_BigIntReset(&den);
        return st;
    }
    st = Reduce(&num, &den);
    if (!XM_SUCCEEDED(st)) {
        xm::arith::XmI_BigIntReset(&num);
        xm::arith::XmI_BigIntReset(&den);
        return st;
    }
    return Publish(&num, &den, out);
}

XmStatus XmRational_Neg(const XmRational a, XmRational* out)
{
    if ((a == nullptr) || (out == nullptr)) {
        return XM_BAD_PARAM;
    }
    XmBigIntRep num = xm::arith::XmI_BigIntEmptyRep();
    XmBigIntRep den = xm::arith::XmI_BigIntEmptyRep();
    XmStatus st = xm::arith::XmI_BigIntCopyTo(&a->rep.num, &num);
    if (XM_SUCCEEDED(st)) {
        st = xm::arith::XmI_BigIntCopyTo(&a->rep.den, &den);
    }
    if (!XM_SUCCEEDED(st)) {
        xm::arith::XmI_BigIntReset(&num);
        xm::arith::XmI_BigIntReset(&den);
        return st;
    }
    xm::arith::XmI_BigIntSetSign(&num, -num.sign);
    return Publish(&num, &den, out);
}

XmStatus XmRational_Abs(const XmRational a, XmRational* out)
{
    if ((a == nullptr) || (out == nullptr)) {
        return XM_BAD_PARAM;
    }
    XmBigIntRep num = xm::arith::XmI_BigIntEmptyRep();
    XmBigIntRep den = xm::arith::XmI_BigIntEmptyRep();
    XmStatus st = xm::arith::XmI_BigIntCopyTo(&a->rep.num, &num);
    if (XM_SUCCEEDED(st)) {
        st = xm::arith::XmI_BigIntCopyTo(&a->rep.den, &den);
    }
    if (!XM_SUCCEEDED(st)) {
        xm::arith::XmI_BigIntReset(&num);
        xm::arith::XmI_BigIntReset(&den);
        return st;
    }
    xm::arith::XmI_BigIntSetSign(&num, 1);
    return Publish(&num, &den, out);
}

XmStatus XmRational_Cmp(const XmRational a, const XmRational b, int32_t* sign)
{
    if ((a == nullptr) || (b == nullptr) || (sign == nullptr)) {
        return XM_BAD_PARAM;
    }
    const XmRationalOpaque* pa = static_cast<const XmRationalOpaque*>(a);
    const XmRationalOpaque* pb = static_cast<const XmRationalOpaque*>(b);
    XmBigIntRep left = xm::arith::XmI_BigIntEmptyRep();
    XmBigIntRep right = xm::arith::XmI_BigIntEmptyRep();
    XmStatus st = MulSigned(&pa->rep.num, &pb->rep.den, &left);
    if (XM_SUCCEEDED(st)) {
        st = MulSigned(&pb->rep.num, &pa->rep.den, &right);
    }
    if (!XM_SUCCEEDED(st)) {
        xm::arith::XmI_BigIntReset(&left);
        xm::arith::XmI_BigIntReset(&right);
        return st;
    }
    *sign = CmpSigned(&left, &right);
    xm::arith::XmI_BigIntReset(&left);
    xm::arith::XmI_BigIntReset(&right);
    return XM_OK;
}

/* ── 文本化（两段式）────────────────────────────────────────────────────── */

XmStatus XmRational_ToStr(const XmRational v, char* buf, size_t cap, size_t* len)
{
    if ((v == nullptr) || (len == nullptr)) {
        return XM_BAD_PARAM;
    }
    XmBigInt numHandle = nullptr;
    XmBigInt denHandle = nullptr;
    XmBigIntRep numCopy = xm::arith::XmI_BigIntEmptyRep();
    XmBigIntRep denCopy = xm::arith::XmI_BigIntEmptyRep();
    XmStatus st = xm::arith::XmI_BigIntCopyTo(&v->rep.num, &numCopy);
    if (XM_SUCCEEDED(st)) {
        st = xm::arith::XmI_BigIntCopyTo(&v->rep.den, &denCopy);
    }
    if (XM_SUCCEEDED(st)) {
        st = xm::arith::XmI_BigIntMakeHandle(&numCopy, &numHandle);
    }
    if (XM_SUCCEEDED(st)) {
        st = xm::arith::XmI_BigIntMakeHandle(&denCopy, &denHandle);
    }
    if (!XM_SUCCEEDED(st)) {
        xm::arith::XmI_BigIntReset(&numCopy);
        xm::arith::XmI_BigIntReset(&denCopy);
        XmBigInt_Release(numHandle);
        XmBigInt_Release(denHandle); /* 防御性：失败时 denHandle 必为 NULL */
        return st;
    }
    size_t numLen = 0u;
    size_t denLen = 0u;
    st = XmBigInt_ToStr(numHandle, nullptr, 0u, &numLen);
    if (XM_SUCCEEDED(st)) {
        st = XmBigInt_ToStr(denHandle, nullptr, 0u, &denLen);
    }
    if (!XM_SUCCEEDED(st)) {
        XmBigInt_Release(numHandle);
        XmBigInt_Release(denHandle);
        return st;
    }
    const bool denIsOne = (v->rep.den.nlimbs == 1) && (v->rep.den.limbs[0] == 1ULL) &&
                          (v->rep.den.sign == 1);
    const size_t need = denIsOne ? numLen : numLen + 1u + denLen;
    if (cap == 0u) {
        *len = need;
        XmBigInt_Release(numHandle);
        XmBigInt_Release(denHandle);
        return XM_OK;
    }
    if (buf == nullptr) {
        XmBigInt_Release(numHandle);
        XmBigInt_Release(denHandle);
        return XM_BAD_PARAM;
    }
    if (cap < need) {
        *len = need; /* XM_OVERFLOW 必须写需求数 */
        XmBigInt_Release(numHandle);
        XmBigInt_Release(denHandle);
        return XM_OVERFLOW;
    }
    /* ★ 22 篇 §3.1（通用判据，D-105）：失败路径**一律不写任何调用方出参**。
     *   ⇒ 原实现把**调用方的 `buf` 直接交给下层 `XmBigInt_ToStr` 写**（P3），
     *     且是「先写分子 + '/'、再写分母」（P2）⇒ 分母那次十进制转换若分配失败
     *     （`XM_OOM`），调用方的 `buf` 里已留下**半截文本**，而 `*len` 仍未写
     *     ⇒ 调用方无从分辨（这正是公共头「除 XM_OVERFLOW 外不写 len 与 buf」的
     *     反例）。
     *   ⇒ 正解：**内部工作区算完 → 最后一次性提交**：先在内部缓冲里把全文拼好，
     *     全部可能失败的步骤做完之后，再一次性拷进调用方的 `buf`。 */
    void* rawText = nullptr;
    st = XmMem_Alloc(need + 1u, &rawText);
    if (!XM_SUCCEEDED(st)) {
        XmBigInt_Release(numHandle);
        XmBigInt_Release(denHandle);
        return st; /* `XM_OOM`：`buf` 与 `*len` 保持调用方原值 */
    }
    char* text = static_cast<char*>(rawText);
    size_t written = 0u;
    st = XmBigInt_ToStr(numHandle, text, need + 1u, &written);
    if (XM_SUCCEEDED(st) && !denIsOne) {
        text[written] = '/';
        ++written;
        size_t denWritten = 0u;
        st = XmBigInt_ToStr(denHandle, text + written, (need + 1u) - written, &denWritten);
        if (XM_SUCCEEDED(st)) {
            written += denWritten;
        }
    }
    if (!XM_SUCCEEDED(st)) {
        XmMem_Free(rawText);
        XmBigInt_Release(numHandle);
        XmBigInt_Release(denHandle);
        return st; /* 失败：`buf` 与 `*len` 保持调用方原值 */
    }
    /* ★ 一次性提交：此后再无任何可能失败的调用 */
    std::memcpy(buf, text, written);
    XmMem_Free(rawText);
    /* ★ 两个临时句柄是**本函数自己**借来用的（**不是**调用方的）⇒ **成功路径也
     *   必须归还**（22 篇 §3.1：内部工作区的资源在**每一个**出口都要回收）。
     *   ⚠ 漏掉这一步 ⇒ 每次成功调用都泄漏两个 BigInt 句柄 + 它们的尾数缓冲
     *   （ASan 读数：NegPath 48 B / 4 次；Symbolic 971,472 B / 80,562 次）。 */
    XmBigInt_Release(numHandle);
    XmBigInt_Release(denHandle);
    *len = written;
    return XM_OK;
}

XmStatus XmRational_FromStr(const char* s, XmRational* out)
{
    /* 空串判**坏参数**（2026-10-24 rev4，V2-002 裁定；与 V2-001 同款）：空串
     *   **既不是**非法数字字符、**也不是**「只有符号没有数字」⇒ 按 03 篇 §5.1
     *   的区分意图属 `XM_BAD_PARAM`（参数脏了）而非 `XM_DOMAIN`（数学上不存在）。
     *   公共头的 `@retval` 清单本就含 `XM_BAD_PARAM` ⇒ **公共面零变更**。 */
    if ((s == nullptr) || (s[0] == '\0') || (out == nullptr)) {
        return XM_BAD_PARAM;
    }
    size_t slash = 0u;
    bool found = false;
    for (size_t i = 0u; s[i] != '\0'; ++i) {
        if (s[i] == '/') {
            if (found) {
                return XM_DOMAIN; /* 多个 '/'：非法串 */
            }
            found = true;
            slash = i;
        }
    }
    const size_t numLen = found ? slash : std::strlen(s);
    char* numText = nullptr;
    char* denText = nullptr;
    void* rawNum = nullptr;
    void* rawDen = nullptr;
    XmStatus st = XmMem_Alloc(numLen + 1u, &rawNum);
    if (XM_SUCCEEDED(st)) {
        numText = static_cast<char*>(rawNum);
        for (size_t i = 0u; i < numLen; ++i) {
            numText[i] = s[i];
        }
        numText[numLen] = '\0';
    }
    if (XM_SUCCEEDED(st)) {
        const size_t denLen = found ? (std::strlen(s) - slash - 1u) : 1u;
        st = XmMem_Alloc(denLen + 1u, &rawDen);
        if (XM_SUCCEEDED(st)) {
            denText = static_cast<char*>(rawDen);
            if (found) {
                for (size_t i = 0u; i < denLen; ++i) {
                    denText[i] = s[slash + 1u + i];
                }
            } else {
                denText[0] = '1';
            }
            denText[denLen] = '\0';
        }
    }
    XmBigInt numHandle = nullptr;
    XmBigInt denHandle = nullptr;
    if (XM_SUCCEEDED(st)) {
        st = XmBigInt_FromStr(numText, 10, &numHandle);
    }
    if (XM_SUCCEEDED(st)) {
        st = XmBigInt_FromStr(denText, 10, &denHandle);
    }
    XmMem_Free(numText);
    XmMem_Free(denText);
    if (!XM_SUCCEEDED(st)) {
        XmBigInt_Release(numHandle);
        XmBigInt_Release(denHandle);
        return st;
    }
    st = XmRational_FromBigInts(numHandle, denHandle, out);
    XmBigInt_Release(numHandle);
    XmBigInt_Release(denHandle);
    return st;
}

/* ── 转换：精确有理数 → double（精确缩放 + 就近取偶）──────────────────── */

XmStatus XmRational_ToDouble(const XmRational v, double* out, XmErrBound* err)
{
    /* `err` 是**必填**出参（03 篇 §8 范式 1 第 2 条 / §3.3）：不传即坏参数。 */
    if ((v == nullptr) || (out == nullptr) || (err == nullptr)) {
        return XM_BAD_PARAM;
    }
    const XmRationalRep& rep = v->rep;
    if (rep.num.sign == 0) {
        *out = 0.0; /* 零 ⇒ +0.0（**正零**；零的规范形是 0/1） */
        xm::arith::XmI_WriteErrBound(err, false, true, 0.0); /* 零 ⇒ 精确 */
        return XM_OK;
    }
    /* 本入口的**工作窗口** = 本层的有理数幅值边界（分子/分母各 ≤ 64 位，
       `XmRational_MaxBits`）⇒ 超出即表示能力边界（构造点已强制，不可达） */
    if ((rep.num.nlimbs > 1) || (rep.den.nlimbs > 1)) {
        return XM_UNSUPPORTED;
    }
    if (rep.den.nlimbs == 0) {
        return XM_DOMAIN; /* 分母为零（值域外）；不可达：分母恒正（04 篇 §2.1） */
    }
    const uint64_t numMag = rep.num.limbs[0]; /* 分子幅值 */
    const uint64_t denMag = rep.den.limbs[0]; /* 分母（恒 > 0） */
    /* 「精确」的**充要判据**（2026-10-24 rev4，V2-003 同口径复核）：约分后的
     *   `p/q` 能在 f64 中**精确表示** ⟺ ① `q` 是 **2 的幂**（f64 是二进有理数，
     *   分母含其它素因子 ⇒ 必然不可精确表示）**且** ② `p` 的**有效位长** ≤ 53
     *   （f64 有 53 位有效尾数）。⚠ 这与整数的判据**不是同一个**：整数的分母恒
     *   为 1 ⇒ 判据退化为「有效位长 ≤ 53」；有理数多一条「分母是 2 的幂」的
     *   前置条件 ⇒ **不强行统一**（差异说明见 04 篇 §5）。 */
    const bool denIsPow2 = ((denMag & (denMag - 1ULL)) == 0ULL);
    const int32_t numTrailingZeros =
        (numMag == 0ULL) ? 0 : static_cast<int32_t>(std::countr_zero(numMag));
    const int32_t numEffBits =
        (numMag == 0ULL)
            ? 0
            : 64 - numTrailingZeros -
                  static_cast<int32_t>(std::countl_zero(numMag));
    const bool exactRepresentable = denIsPow2 && (numEffBits <= 53);
    /* ── 1. 规格化：分子与分母各自左移，使最高位落在 bit 63 ── */
    const int32_t numBits = 64 - static_cast<int32_t>(std::countl_zero(numMag));
    const int32_t denBits = 64 - static_cast<int32_t>(std::countl_zero(denMag));
    const uint64_t numNorm = numMag << (64 - numBits);
    const uint64_t denNorm = denMag << (64 - denBits);
    /* 真值 = (numNorm/denNorm)·2^k，且 numNorm/denNorm ∈ [1/2, 2) */
    const int32_t k = numBits - denBits;
    /* numNorm ≥ denNorm ⟺ 真值 ≥ 2^k ⟺ 无偏指数取 k；否则取 k−1 */
    int32_t expo = (numNorm >= denNorm) ? k : (k - 1);
    /* ── 2. 精确长除法：整数部分 + 53 位尾数 + 精确余数 ── */
    uint64_t rem = 0ULL;
    uint64_t intPart = 0ULL;
    for (int32_t i = 63; i >= 0; --i) {
        uint64_t next = 0ULL;
        const uint64_t qbit = DivStep(rem, (numNorm >> i) & 1ULL, denNorm, &next);
        rem = next;
        intPart = (intPart << 1) | qbit;
    }
    /* intPart ∈ {0,1}（numNorm/denNorm < 2）；rem = numNorm mod denNorm */
    uint64_t mant = 0ULL;
    int32_t fracBits = 0;
    if (intPart != 0ULL) {
        mant = 1ULL; /* 整数部分为 1 ⇒ 尾数最高位已定（再移 52 位落在 bit 52） */
        fracBits = 52;
    } else {
        mant = 0ULL;
        fracBits = 53;
    }
    for (int32_t j = 0; j < fracBits; ++j) {
        uint64_t next = 0ULL;
        const uint64_t qbit = DivStep(rem, 0ULL, denNorm, &next);
        rem = next;
        mant = (mant << 1) | qbit;
    }
    /* ── 3. 就近舍入到偶（用精确余数与分母比较 ⇒ 避开 2·rem 的溢出）── */
    const uint64_t mirror = denNorm - rem; /* rem < denNorm ⇒ 无下溢 */
    bool roundUp = false;
    if (rem > mirror) {
        roundUp = true; /* 2·rem > denNorm ⇒ 超过半 ulp ⇒ 进位 */
    } else if (rem == mirror) {
        roundUp = (mant & 1ULL) != 0ULL; /* 2·rem == denNorm ⇒ 恰在半 ulp ⇒ 中点取偶 */
    }
    if (roundUp) {
        ++mant;
        if (mant == (1ULL << 53)) {
            mant >>= 1; /* 尾数进位 ⇒ 规格化右移一位（指数 +1） */
            ++expo;
        }
    }
    /* ── 4. 值域判定与位模式组装 ── */
    if (expo > 1023) {
        return XM_DOMAIN; /* 上溢：舍入后超出 DBL_MAX（值域外，03 篇 §5.1） */
    }
    if (expo < -1022) {
        return XM_DOMAIN; /* 下溢：真值落在次正规区间（含"舍入后为 0"） */
    }
    const uint64_t biased = static_cast<uint64_t>(expo + 1023);
    uint64_t outBits = (biased << 52) | (mant - (1ULL << 52));
    if (rep.num.sign < 0) {
        outBits |= 0x8000000000000000ULL;
    }
    *out = std::bit_cast<double>(outBits);
    /* 误差界（rev3 已发布的契约，机器化；不是新增承诺）：
     *   相对上界 = 2^-51（实现走精确长除法 ⇒ 实际最坏 ≈ 2^-53，余量 4.01 倍）；
     *   绝对形式 = 2^-50 × |*out|（同一上界的绝对形式，因子 2 是安全余量：
     *   |*out| 与真值之差 ≤ ½ ulp ⇒ 2^-50·|*out| ≥ 2^-51·|真值|）。
     * ⚠ `abs` **不取 0**：取 0 等于宣称「误差为 0」⇒ 与「发生了舍入」矛盾。
     * ★ **精确档**（V2-003 同口径复核）：`p/q` 精确可表示（分母是 2 的幂且分子
     *   有效位 ≤ 53）⇒ 真误差恒为 0 ⇒ 按 03 篇 §3.1 的三档口径给 `{0, 0}`
     *   （**只**表示精确）⇒ 否则上面的有限界。 */
    if (exactRepresentable) {
        xm::arith::XmI_WriteErrBound(err, false, true, 0.0);
        return XM_OK;
    }
    const uint64_t magBits = outBits & 0x7FFFFFFFFFFFFFFFULL;
    err->abs = std::bit_cast<double>(magBits) * xm::arith::XmI_Pow2Int(-50);
    err->rel = xm::arith::XmI_Pow2Int(-51);
    return XM_OK;
}
