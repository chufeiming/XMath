/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   BigReal.cpp
 *  模块:   arith（L0 精确与任意精度算术） / bigreal（多精度实数公共 API）
 *  职责:   XmBigReal 句柄的公共 ABI 实现（生命周期、精度、算术、比较、文本化）
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 句柄只是「一个 Rep 的所有者」，复制必须显式**（04 篇 §2.4 纪律 1）：
 *      尾数是可写资源，浅拷贝即双重释放。故本文件的每个「产出句柄」的函数都走
 *      同一条路径：局部 Rep → 校验 → 移交给新句柄（所有权转移，不是指针复制）。
 *
 *      **R2 失败不写出参，且失败时局部 Rep 必须释放**（22 篇 §3.1）：中间产物若在
 *      失败路径上泄漏，ASan 会把它变成红 ⇒ 每个失败分支都显式释放局部 Rep。
 *
 *      **R3 算术复用既有 limb 内核**（04 篇 §6 锚点 24）：加减乘除一律经
 *      `XmI_BigInt*Mag`（`src/Arith/Backend/BigIntBuiltin.cpp`）⇒ 本层**不持有
 *      第二份** limb 算术；本层只补**位操作**（移位 / 位提取）与帧的构造
 *      （`Arith/Internal/BigRealCore.hpp`）。
 *
 *      **R4 精度降级必须可预知**（04 篇 §4.3 纪律 5）：`SetPrec` 的请求精度大于
 *      本构型上限（53）时**调用成功**并降级；`SetPrecExact` 则**明确失败**
 *      （XM_UNSUPPORTED）⇒ 两条路都给，由调用方按需求选。
 *
 *      **R5 误差界给三档（2026-10-24 rev2，M2 整改）**：① **未发生任何舍入** ⇒
 *      `{0, 0}`（⇒ 可判定为精确）；② 发生舍入且**精度未退化** ⇒ **有限绝对界**
 *      `{abs, 0}`（`abs` = **对齐截断残差上界** `2^帧LSB` **＋** **末步舍入上界**
 *      `k·ulp_p(结果)`，两项**相加**才是总上界 ⇒ 只给「0.5·ulp」会漏掉保护位
 *      带来的残差 ⇒ 那是**假陈述**）；③ **精度退化**（该值曾被请求超过本构型
 *      上限的精度、实际按上限算）⇒ `{+inf, +inf}`（**误差界未知**：请求精度与
 *      实际精度之差没有一般性上界，03 篇 §3.3）。⇒ `err` 出参**必填**：传 NULL
 *      ⇒ `XM_BAD_PARAM`（03 篇 §8 范式 1 第 2 条）。
 *
 *      **R5b 降级留痕是「值的历史」，不是「值的性质」**：`Rep.degraded` 记录
 *      「该值曾被请求 > 53 位而按 53 位算」⇒ 此后它的运算与转换给 `{+inf,+inf}`；
 *      按**可满足**的精度重设（`SetPrec(p ≤ 53)` / `SetPrecExact(p ≤ 53)`）后
 *      **清除** ⇒ 误差界回到有限档。算术结果的留痕 = 两个操作数留痕的**或**。
 *
 *      **R6 十进制文本化给「精确展开」**（本层的身份是精确值语义底座）：实数的值
 *      是二进有理数 ⇒ 它的十进制展开**必为有限** ⇒ 直接给精确展开比给一个带舍入
 *      的近似串更诚实（近似串会引入第二份「真相」）。幅值过大 ⇒ XM_UNSUPPORTED。
 *------------------------------------------------------------------------------
 *  依赖:   core/mem、core/status、core/precision、arith/bigreal、
 *          arith/internal/types、arith/internal/bigrealcore、
 *          arith/internal/arithnum
 *  导出:   XmBigReal_Release、XmBigReal_Copy、XmBigReal_New、XmBigReal_SetPrec、
 *          XmBigReal_SetPrecExact、XmBigReal_GetPrec、XmBigReal_GetRnd、
 *          XmBigReal_MaxPrecision、XmBigReal_Sign、XmBigReal_IsZero、
 *          XmBigReal_Add、XmBigReal_Sub、XmBigReal_Mul、XmBigReal_Div、
 *          XmBigReal_Cmp、XmBigReal_Neg、XmBigReal_Abs、XmBigReal_ToStr
 *  不变量: 产出的 Rep 恒满足 prec ≥ 2、尾数最高位规范化置 1、零的唯一表示是
 *          sign == 0；失败路径不改写任何出参；XM_OVERFLOW 路径写入需求长度
 *  线程:   confined（无全局可变状态；句柄由调用方独占）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-24  rev1  初版（W-L1：L0-Arith 多精度实数公共 API）
 *      2026-10-24  rev2  M1/M2/M4 整改：算术入口的 `err` 改**必填**（NULL ⇒
 *                    `XM_BAD_PARAM`）；误差界改**三档**（精确 / 有限绝对界 / 退化
 *                    未知）；`Rep` 追加**降级留痕**字段 `degraded` 并在
 *                    `New`/`SetPrec`/`SetPrecExact`/`Copy`/`Neg`/`Abs`/算术上
 *                    按 R5b 传播
 *      2026-10-25  rev3  W-N6c：整改 **A-170**（26 篇台账）—— `BinaryOp`
 *                    （`XmBigReal_Add`/`Sub`/`Mul`/`Div`）**先写 `err` 出参、后
 *                    `Publish` 句柄** ⇒ `Publish` 的句柄分配失败（`XM_OOM`）时
 *                    `err` 已被改写 ⇒ 与 22 篇 §3.1「其余失败一律不写」相悖。
 *                    ⇒ 改为「先 `Publish`、成功后才写 `err`」（**4 处**：
 *                    三个零参与分支 + 通用分支）。**公共签名与 ABI 零漂移**
 *============================================================================*/

#include "XMath/Arith/BigReal.h"

#include <bit>
#include <cstddef>
#include <cstdint>

#include "XMath/Core/Mem.h"
#include "XMath/Core/Status.h"

#include "Arith/Internal/ArithNum.hpp"
#include "Arith/Internal/BigRealCore.hpp"
#include "Arith/Internal/BigRealMpfr.hpp"
#include "Arith/Internal/Types.hpp"

namespace {

using xm::arith::XmBigIntRep;
using xm::arith::XmBigRealRep;
using xm::arith::XmI_BigRealDir;
using xm::arith::XmI_BigRealFrame;
using xm::arith::kXmIBigRealFrameWords;
using xm::arith::XmI_BigRealRounded;

/// 十进制文本化：整数部分的位数上限
constexpr int32_t kXmBigRealMaxIntDigits = 4096;

/// 十进制文本化：小数部分的位数上限
constexpr int32_t kXmBigRealMaxFracDigits = 4096;

/// 舍入模式是否合法（XM_RND_* 的五个值）
bool ValidRnd(int32_t rnd)
{
    return (rnd >= static_cast<int32_t>(XM_RND_NEAREST_EVEN)) &&
           (rnd <= static_cast<int32_t>(XM_RND_AWAY_FROM_ZERO));
}

#if !XM_HAVE_MPFR
/// 「模式 + 符号」⇒ 幅值舍入方向
/// @note 定向模式是**按值**定义的（向 +∞ ⇒ 值增大），而本层的帧只处理**幅值**
///       ⇒ 负值的定向模式必须反转（负值向 +∞ ⇒ 幅值**变小**）。
/// @note ⚠ 本助手**只服务帧 + 舍入内核**（回退路径）⇒ MPFR 构型下它**不被使用**
///       ⇒ 整段用条件编译围起来（否则 -Werror=unused-function 判红）。
XmI_BigRealDir DirFor(int32_t rnd, int8_t sign)
{
    switch (rnd) {
        case static_cast<int32_t>(XM_RND_NEAREST_EVEN):
            return xm::arith::XM_I_BIGREAL_DIR_NEAREST;
        case static_cast<int32_t>(XM_RND_TOWARD_ZERO):
            return xm::arith::XM_I_BIGREAL_DIR_DOWN;
        case static_cast<int32_t>(XM_RND_AWAY_FROM_ZERO):
            return xm::arith::XM_I_BIGREAL_DIR_UP;
        case static_cast<int32_t>(XM_RND_TOWARD_POS):
            return (sign > 0) ? xm::arith::XM_I_BIGREAL_DIR_UP : xm::arith::XM_I_BIGREAL_DIR_DOWN;
        case static_cast<int32_t>(XM_RND_TOWARD_NEG):
        default:
            return (sign > 0) ? xm::arith::XM_I_BIGREAL_DIR_DOWN : xm::arith::XM_I_BIGREAL_DIR_UP;
    }
}
#endif /* !XM_HAVE_MPFR */

/// 由实数的 Rep 造一个**只读**的尾数视图（不复制数据）
/// @note 调用方**不得**把它当输出参数传给会写 out 的内核（它是浅视图）。
XmBigIntRep MantView(const XmBigRealRep* rep)
{
    XmBigIntRep view;
    view.sign = 1;
    view.nlimbs = xm::arith::XmI_BigRealWords(rep->prec);
    view.limbs = rep->limbs;
    return view;
}

/// 分配实数句柄（尾数字数由精度决定；零值）
XmBigRealOpaque* AllocHandle(int32_t prec)
{
    void* raw = nullptr;
    if (!XM_SUCCEEDED(XmMem_Alloc(sizeof(XmBigRealOpaque), &raw))) {
        return nullptr;
    }
    XmBigRealOpaque* handle = static_cast<XmBigRealOpaque*>(raw);
    handle->rep.sign = 0;
    handle->rep.prec = prec;
    handle->rep.exp2 = 0;
    handle->rep.limbs = nullptr;
    handle->rep.rnd = static_cast<int8_t>(XM_RND_NEAREST_EVEN);
    handle->rep.degraded = 0; /* 构造点一律「未降级」；降级只由 SetPrec 置位 */
    const int32_t words = xm::arith::XmI_BigRealWords(prec);
    void* limbsRaw = nullptr;
    if (!XM_SUCCEEDED(XmMem_Alloc(static_cast<size_t>(words) * sizeof(uint64_t), &limbsRaw))) {
        XmMem_Free(handle);
        return nullptr;
    }
    uint64_t* limbs = static_cast<uint64_t*>(limbsRaw);
    for (int32_t i = 0; i < words; ++i) {
        limbs[i] = 0ULL;
    }
    handle->rep.limbs = limbs;
    return handle;
}

/// 释放实数句柄（NULL 安全）
void FreeHandle(XmBigRealOpaque* handle)
{
    if (handle == nullptr) {
        return;
    }
    if (handle->rep.limbs != nullptr) {
        XmMem_Free(handle->rep.limbs);
        handle->rep.limbs = nullptr;
    }
    XmMem_Free(handle);
}

/// 由 Rep 产出句柄（所有权转移；失败不写出参）
XmStatus Publish(XmBigRealRep* rep, XmBigReal* out)
{
    return xm::arith::XmI_BigRealPublish(rep, out);
}

#if !XM_HAVE_MPFR
/// 由舍入产出构造实数 Rep（尾数缓冲由 Rep 持有）
XmStatus MakeRepFromRounded(int8_t sign, int32_t prec, int64_t exp2, int8_t rnd,
                             const XmI_BigRealRounded* r, XmBigRealRep* rep)
{
    return xm::arith::XmI_BigRealMakeRep(sign, prec, exp2, rnd, r->mag.limbs, r->mag.nlimbs,
                                          rep);
}
#endif /* !XM_HAVE_MPFR */

#if !XM_HAVE_MPFR
/// 把尾数加宽到目标精度（左移补齐；**精确**：值不变）
XmStatus WidenMag(const XmBigIntRep* mag, int32_t precOld, int32_t precNew, XmBigIntRep* out)
{
    const XmStatus st = xm::arith::XmI_BigRealCopyMag(mag, kXmIBigRealFrameWords, out);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    const int32_t fill = precNew - precOld;
    if (fill > 0) {
        xm::arith::XmI_BigRealShiftLeft(out, fill);
    }
    return XM_OK;
}
#endif /* !XM_HAVE_MPFR */

/// 二元算术的公共骨架
enum XmBigRealOp {
    XM_BIGREAL_OP_ADD = 0,
    XM_BIGREAL_OP_SUB = 1,
    XM_BIGREAL_OP_MUL = 2,
    XM_BIGREAL_OP_DIV = 3
};

XmStatus BinaryOp(XmBigRealOp op, const XmBigReal a, const XmBigReal b, int32_t rnd,
                  XmBigReal* out, XmErrBound* err)
{
    /* `err` 是**必填**出参（03 篇 §8 范式 1 第 2 条 / §3.3）：不传即坏参数。 */
    if ((a == nullptr) || (b == nullptr) || (out == nullptr) || (err == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (!ValidRnd(rnd)) {
        return XM_BAD_PARAM;
    }
    const XmBigRealRep* ra = &static_cast<XmBigRealOpaque*>(a)->rep;
    const XmBigRealRep* rb = &static_cast<XmBigRealOpaque*>(b)->rep;

    /* 除零：值域外（03 篇 §5.3 的最后一档；不静默产生 inf） */
    if ((op == XM_BIGREAL_OP_DIV) && (rb->sign == 0)) {
        return XM_DOMAIN;
    }

    /* 结果精度 = 两操作数精度的较大者（操作数自身的误差不计入本次运算） */
    const int32_t prec = (ra->prec > rb->prec) ? ra->prec : rb->prec;
    /* 降级留痕 = 两个操作数留痕的**或**（R5b）：任一操作数的精度曾被降级 ⇒
     *   本次结果的误差界**未知**（请求精度与实际精度之差没有一般性上界）。 */
    const bool degraded = (ra->degraded != 0) || (rb->degraded != 0);

    XmBigRealRep result;
    result.sign = 0;
    result.prec = prec;
    result.exp2 = 0;
    result.limbs = nullptr;
    result.rnd = static_cast<int8_t>(rnd);
    result.degraded = degraded ? 1 : 0;

    /* 零参与 ⇒ 结果由另一侧决定（精确；不引入舍入） */
    const bool aZero = (ra->sign == 0);
    const bool bZero = (rb->sign == 0);
    if ((op == XM_BIGREAL_OP_MUL) && (aZero || bZero)) {
        const XmStatus st = xm::arith::XmI_BigRealMakeRep(0, prec, 0, static_cast<int8_t>(rnd), nullptr, 0, &result);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        /* ★ A-170（22 篇 §3.1）：`err` 的写入必须排在**全部可能失败点之后**
         *   ⇒ 先 `Publish`（它可能 `XM_OOM`），成功后才写 `err`。 */
        const XmStatus pubSt = Publish(&result, out);
        if (!XM_SUCCEEDED(pubSt)) {
            return pubSt; /* 失败：`err` 保持调用方原值 */
        }
        xm::arith::XmI_WriteErrBound(err, degraded, true, 0.0);
        return XM_OK;
    }
    if ((op == XM_BIGREAL_OP_DIV) && aZero) {
        const XmStatus st = xm::arith::XmI_BigRealMakeRep(0, prec, 0, static_cast<int8_t>(rnd), nullptr, 0, &result);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        const XmStatus pubSt = Publish(&result, out);
        if (!XM_SUCCEEDED(pubSt)) {
            return pubSt; /* 失败：`err` 保持调用方原值 */
        }
        xm::arith::XmI_WriteErrBound(err, degraded, true, 0.0);
        return XM_OK;
    }
    if ((op != XM_BIGREAL_OP_MUL) && (op != XM_BIGREAL_OP_DIV) && (aZero && bZero)) {
        const XmStatus st = xm::arith::XmI_BigRealMakeRep(0, prec, 0, static_cast<int8_t>(rnd), nullptr, 0, &result);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        const XmStatus pubSt = Publish(&result, out);
        if (!XM_SUCCEEDED(pubSt)) {
            return pubSt; /* 失败：`err` 保持调用方原值 */
        }
        xm::arith::XmI_WriteErrBound(err, degraded, true, 0.0);
        return XM_OK;
    }

#if XM_HAVE_MPFR
    /* ── MPFR 路径（`XM_HAVE_MPFR=1`）：真多精度 + 正确舍入 ────────────────
     *   04 篇 §4.3 纪律 5 的 **ON 路径**：结果精度 = 两个操作数精度的较大者，
     *   由 MPFR 做**正确舍入**（不是「先舍入再修正」）⇒ 误差界只剩**一项**
     *   （末步舍入的 `k·ulp_p`），没有回退路径那条「对齐截断残差」第二项。
     *   ⚠ **降级留痕的口径与 OFF 路径保持一致**（盒式头 R5b 的「或」只在
     *   **本次运算的误差界**上生效；产出值的留痕由 `MakeRep` 统一置 0）——
     *   两构型的**可观测行为**因此一致（18 篇 §5「语义不变」）。 */
    {
        xm::arith::XmI_MpfrOp mop = xm::arith::XM_I_MPFR_ADD;
        switch (op) {
            case XM_BIGREAL_OP_ADD:
                mop = xm::arith::XM_I_MPFR_ADD;
                break;
            case XM_BIGREAL_OP_SUB:
                mop = xm::arith::XM_I_MPFR_SUB;
                break;
            case XM_BIGREAL_OP_MUL:
                mop = xm::arith::XM_I_MPFR_MUL;
                break;
            default:
                mop = xm::arith::XM_I_MPFR_DIV;
                break;
        }
        xm::arith::XmI_MpfrResult mp;
        mp.rep.sign = 0;
        mp.rep.prec = prec;
        mp.rep.exp2 = 0;
        mp.rep.limbs = nullptr;
        mp.rep.rnd = static_cast<int8_t>(rnd);
        mp.rep.degraded = 0;
        mp.exact = false;
        mp.absBound = 0.0;
        const XmStatus st = xm::arith::XmI_MpfrBinary(mop, ra, rb, prec, static_cast<int32_t>(rnd),
                                                     &mp);
        if (!XM_SUCCEEDED(st)) {
            return st; /* 失败：不写 `out` 与 `err`（22 篇 §3.1） */
        }
        /* ★ A-170：先 `Publish`、成功后才写 `err`（发布失败 ⇒ `err` 不动） */
        const XmStatus pubSt = Publish(&mp.rep, out);
        if (!XM_SUCCEEDED(pubSt)) {
            return pubSt;
        }
        xm::arith::XmI_WriteErrBound(err, degraded, mp.exact, mp.absBound);
        return XM_OK;
    }
#else
    const XmBigIntRep ma = MantView(ra);
    const XmBigIntRep mb = MantView(rb);
    const int64_t lsbA = ra->exp2 - ra->prec;
    const int64_t lsbB = rb->exp2 - rb->prec;

    /* 加宽到结果精度（精确左移；值不变） */
    XmBigIntRep wa = xm::arith::XmI_BigIntEmptyRep();
    XmBigIntRep wb = xm::arith::XmI_BigIntEmptyRep();
    XmStatus st = WidenMag(&ma, ra->prec, prec, &wa);
    if (XM_SUCCEEDED(st)) {
        st = WidenMag(&mb, rb->prec, prec, &wb);
    }
    if (!XM_SUCCEEDED(st)) {
        xm::arith::XmI_BigIntReset(&wa);
        xm::arith::XmI_BigIntReset(&wb);
        return st;
    }
    const int64_t wlsbA = lsbA - (prec - ra->prec);
    const int64_t wlsbB = lsbB - (prec - rb->prec);

    /* 构造工作帧 */
    XmI_BigRealFrame frame;
    xm::arith::XmI_BigRealFrameInit(&frame);
    int8_t sign = 0;
    switch (op) {
        case XM_BIGREAL_OP_ADD:
            if (aZero) {
                sign = rb->sign;
                st = xm::arith::XmI_BigRealAddFrame(&wb, wlsbB, &wb, wlsbB, &frame);
            } else if (bZero) {
                sign = ra->sign;
                st = xm::arith::XmI_BigRealAddFrame(&wa, wlsbA, &wa, wlsbA, &frame);
            } else if (ra->sign == rb->sign) {
                sign = ra->sign;
                st = xm::arith::XmI_BigRealAddFrame(&wa, wlsbA, &wb, wlsbB, &frame);
            } else {
                const int32_t cmp = xm::arith::XmI_BigRealCmpMag(&wa, wlsbA, prec, &wb, wlsbB,
                                                                  prec);
                if (cmp == 0) {
                    sign = 0;
                    st = xm::arith::XmI_BigRealAddFrame(&wa, wlsbA, &wb, wlsbB, &frame);
                } else if (cmp > 0) {
                    sign = ra->sign;
                    st = xm::arith::XmI_BigRealSubFrame(&wa, wlsbA, &wb, wlsbB, &frame);
                } else {
                    sign = static_cast<int8_t>(-rb->sign);
                    st = xm::arith::XmI_BigRealSubFrame(&wb, wlsbB, &wa, wlsbA, &frame);
                }
            }
            break;
        case XM_BIGREAL_OP_SUB:
            if (aZero && bZero) {
                sign = 0;
                st = xm::arith::XmI_BigRealAddFrame(&wa, wlsbA, &wb, wlsbB, &frame);
            } else if (aZero) {
                sign = static_cast<int8_t>(-rb->sign);
                st = xm::arith::XmI_BigRealSubFrame(&wb, wlsbB, &wb, wlsbB, &frame);
            } else if (bZero) {
                sign = ra->sign;
                st = xm::arith::XmI_BigRealAddFrame(&wa, wlsbA, &wa, wlsbA, &frame);
            } else if (ra->sign == rb->sign) {
                const int32_t cmp = xm::arith::XmI_BigRealCmpMag(&wa, wlsbA, prec, &wb, wlsbB,
                                                                  prec);
                if (cmp == 0) {
                    sign = 0;
                    st = xm::arith::XmI_BigRealAddFrame(&wa, wlsbA, &wb, wlsbB, &frame);
                } else if (cmp > 0) {
                    sign = ra->sign;
                    st = xm::arith::XmI_BigRealSubFrame(&wa, wlsbA, &wb, wlsbB, &frame);
                } else {
                    sign = static_cast<int8_t>(-rb->sign);
                    st = xm::arith::XmI_BigRealSubFrame(&wb, wlsbB, &wa, wlsbA, &frame);
                }
            } else {
                sign = ra->sign;
                st = xm::arith::XmI_BigRealAddFrame(&wa, wlsbA, &wb, wlsbB, &frame);
            }
            break;
        case XM_BIGREAL_OP_MUL:
            sign = static_cast<int8_t>(ra->sign * rb->sign);
            st = xm::arith::XmI_BigRealMulFrame(&wa, wlsbA, &wb, wlsbB, &frame);
            break;
        case XM_BIGREAL_OP_DIV:
        default:
            sign = static_cast<int8_t>(ra->sign * rb->sign);
            st = xm::arith::XmI_BigRealDivFrame(&wa, wlsbA, &wb, wlsbB, prec, &frame);
            break;
    }
    xm::arith::XmI_BigIntReset(&wa);
    xm::arith::XmI_BigIntReset(&wb);
    if (!XM_SUCCEEDED(st)) {
        xm::arith::XmI_BigRealFrameReset(&frame);
        return st;
    }

    /* 舍入到结果精度（幅值方向由模式与符号共同决定） */
    XmI_BigRealRounded rounded;
    xm::arith::XmI_BigRealRoundedInit(&rounded);
    st = xm::arith::XmI_BigRealRoundFrame(&frame, prec, DirFor(rnd, sign), &rounded);
    /* NOTE: 帧的 LSB 指数必须在 Reset 之前取出——它是「对齐截断残差」的上界
     *       （`2^帧LSB`）⇒ 误差界的**第一项**（见 BigRealCore.hpp R5）。 */
    const int64_t frameLsb = frame.lsbExp;
    xm::arith::XmI_BigRealFrameReset(&frame);
    if (!XM_SUCCEEDED(st)) {
        xm::arith::XmI_BigRealRoundedReset(&rounded);
        return st;
    }

    /* 零的唯一表示：尾数为零 ⇒ 符号归零、指数归零（不存在 -0） */
    const bool zeroResult = (xm::arith::XmI_BigIntBitLength(&rounded.mag) == 0);
    if (zeroResult) {
        sign = 0;
    }
    /* NOTE: `exact` 必须在 Reset 之前取出——Reset 会把该标志清成 false。 */
    const bool exact = rounded.exact;
    /* 误差界的**第二项**：末步舍入的上界 = `k·ulp_p(结果)`（就近 k = ½、定向 k = 1）。
     *   `ulp_p` = 结果网格的间距 = `2^(exp2 − prec)`（值 = kept × 2^(exp2 − prec)，
     *   kept 是 prec 位整数 ⇒ 网格间距即其最低位的权重）。 */
    double absBound = 0.0;
    if (!exact) {
        const double residual = xm::arith::XmI_Pow2Int(frameLsb);
        if (zeroResult) {
            /* 结果为零 ⇒ 误差 = |真值| = 残差本身（< 2^帧LSB）；网格无意义。 */
            absBound = residual;
        } else {
            const double ulpP =
                xm::arith::XmI_Pow2Int(rounded.exp2 - static_cast<int64_t>(prec));
            absBound =
                residual + (xm::arith::XmI_RoundFactor(static_cast<XmRnd>(rnd)) * ulpP);
        }
    }
    st = MakeRepFromRounded(sign, prec, rounded.exp2,
                             static_cast<int8_t>(rnd), &rounded, &result);
    xm::arith::XmI_BigRealRoundedReset(&rounded);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    /* ★ A-170（22 篇 §3.1）：`err` 的写入必须排在**全部可能失败点之后** ——
     *   `Publish` 末尾要分配句柄（`XM_OOM` 可达）⇒ 先提交结果句柄，成功后才写
     *   `err`；失败时 `err` 保持调用方原值（22 篇 §3.1 通则；`XM_OOM` 不属 E1/E2）。*/
    const XmStatus pubSt = Publish(&result, out);
    if (!XM_SUCCEEDED(pubSt)) {
        return pubSt; /* 失败：`err` 保持调用方原值 */
    }
    xm::arith::XmI_WriteErrBound(err, degraded, exact, absBound);
    return XM_OK;
#endif /* XM_HAVE_MPFR */
}

/// 十进制展开的构造（精确展开；不含结尾 '\0'）
XmStatus BuildDecimal(const XmBigRealRep* rep, char** outText, size_t* outLen)
{
    *outText = nullptr;
    *outLen = 0;
    if (rep->sign == 0) {
        char* text = nullptr;
        if (!XM_SUCCEEDED(XmMem_Alloc(2, reinterpret_cast<void**>(&text)))) {
            return XM_OOM;
        }
        text[0] = '0';
        *outText = text;
        *outLen = 1;
        return XM_OK;
    }

    const int32_t prec = rep->prec;
    const int64_t expE = rep->exp2 - prec; /* 值 = M × 2^expE */
    const XmBigIntRep mant = MantView(rep);

    XmBigIntRep num = xm::arith::XmI_BigIntEmptyRep();
    XmBigIntRep five = xm::arith::XmI_BigIntEmptyRep();
    int32_t fracDigits = 0; /* 小数位数（0 ⇒ 整数） */
    XmStatus st = XM_OK;

    if (expE >= 0) {
        /* 整数：N = M × 2^expE */
        const double est = (static_cast<double>(expE) + static_cast<double>(prec)) * 0.30102999566398119521 +
                           1.0;
        if (est > static_cast<double>(kXmBigRealMaxIntDigits) + 2.0) {
            return XM_UNSUPPORTED; /* 幅值过大：十进制展开超出能力边界 */
        }
        const int64_t bits = static_cast<int64_t>(prec) + expE;
        const int32_t words = static_cast<int32_t>((bits + 63) / 64) + 1;
        st = xm::arith::XmI_BigRealCopyMag(&mant, words, &num);
        if (XM_SUCCEEDED(st)) {
            xm::arith::XmI_BigRealShiftLeft(&num, static_cast<int32_t>(expE));
        }
    } else {
        /* 小数：值 = M / 2^s = (M × 5^s) / 10^s */
        const int64_t s = -expE;
        if (s > static_cast<int64_t>(kXmBigRealMaxFracDigits)) {
            return XM_UNSUPPORTED;
        }
        fracDigits = static_cast<int32_t>(s);
        /* 5^s */
        st = xm::arith::XmI_BigRealMakeMagU64(5ULL, 1, &five);
        XmBigIntRep acc = xm::arith::XmI_BigIntEmptyRep();
        XmBigIntRep next = xm::arith::XmI_BigIntEmptyRep();
        if (XM_SUCCEEDED(st)) {
            st = xm::arith::XmI_BigIntSetU64(1ULL, 1, &acc);
        }
        for (int64_t i = 0; (i < s) && XM_SUCCEEDED(st); ++i) {
            st = xm::arith::XmI_BigIntMulMag(&acc, &five, &next);
            if (XM_SUCCEEDED(st)) {
                xm::arith::XmI_BigIntMove(&acc, &next);
            }
        }
        xm::arith::XmI_BigIntReset(&five);
        if (XM_SUCCEEDED(st)) {
            st = xm::arith::XmI_BigIntMulMag(&mant, &acc, &num);
        }
        xm::arith::XmI_BigIntReset(&acc);
    }
    if (!XM_SUCCEEDED(st)) {
        xm::arith::XmI_BigIntReset(&num);
        return st;
    }

    /* 十进制数字（高位在前） */
    int32_t ndigits = 0;
    st = xm::arith::XmI_BigIntToDecimal(&num, nullptr, 0, &ndigits);
    if (!XM_SUCCEEDED(st)) {
        xm::arith::XmI_BigIntReset(&num);
        return st;
    }
    char* digits = nullptr;
    if (!XM_SUCCEEDED(XmMem_Alloc(static_cast<size_t>(ndigits) + 1, reinterpret_cast<void**>(&digits)))) {
        xm::arith::XmI_BigIntReset(&num);
        return XM_OOM;
    }
    int32_t written = 0;
    st = xm::arith::XmI_BigIntToDecimal(&num, digits, ndigits, &written);
    xm::arith::XmI_BigIntReset(&num);
    if (!XM_SUCCEEDED(st)) {
        XmMem_Free(digits);
        return st;
    }

    /* 组装：小数点左侧 / 右侧 */
    size_t intLen = 0;
    size_t fracLen = 0;
    size_t padZeros = 0; /* 小数部分的**前导零**个数（值域决定，不得丢） */
    const char* intPart = digits;
    const char* fracPart = digits;
    if (fracDigits > 0) {
        if (written > fracDigits) {
            intLen = static_cast<size_t>(written) - static_cast<size_t>(fracDigits);
            fracLen = static_cast<size_t>(fracDigits);
            fracPart = digits + intLen;
        } else {
            /* 分子位数不足小数位数 ⇒ **前导零必须补齐**（否则小数点位置错位、
             * 值被放大 10^(小数位数 − 分子位数) 倍） */
            intLen = 0;
            fracLen = static_cast<size_t>(fracDigits);
            padZeros = static_cast<size_t>(fracDigits) - static_cast<size_t>(written);
            fracPart = digits;
        }
    } else {
        intLen = static_cast<size_t>(written);
    }
    /* 小数部分去尾随零（**只动末尾**；前导零是有效位，不得动） */
    {
        size_t keep = (fracDigits > 0) ? (fracLen - padZeros) : 0u;
        while ((keep > 0) && (fracPart[keep - 1] == '0')) {
            --keep;
        }
        fracLen = padZeros + keep;
    }
    if (intLen > static_cast<size_t>(kXmBigRealMaxIntDigits)) {
        XmMem_Free(digits);
        return XM_UNSUPPORTED;
    }

    const size_t signLen = (rep->sign < 0) ? 1u : 0u;
    const size_t dotLen = (fracLen > 0) ? 1u : 0u;
    const size_t total = signLen + ((intLen > 0) ? intLen : 1u) + dotLen + fracLen;
    char* text = nullptr;
    if (!XM_SUCCEEDED(XmMem_Alloc(total + 1, reinterpret_cast<void**>(&text)))) {
        XmMem_Free(digits);
        return XM_OOM;
    }
    size_t pos = 0;
    if (signLen > 0) {
        text[pos] = '-';
        ++pos;
    }
    if (intLen > 0) {
        for (size_t i = 0; i < intLen; ++i) {
            text[pos + i] = intPart[i];
        }
        pos += intLen;
    } else {
        text[pos] = '0';
        ++pos;
    }
    if (fracLen > 0) {
        text[pos] = '.';
        ++pos;
        for (size_t i = 0; i < padZeros; ++i) {
            text[pos + i] = '0'; /* 前导零：小数点位置由它决定 */
        }
        pos += padZeros;
        for (size_t i = 0; i < (fracLen - padZeros); ++i) {
            text[pos + i] = fracPart[i];
        }
        pos += (fracLen - padZeros);
    }
    text[pos] = '\0';
    XmMem_Free(digits);
    *outText = text;
    *outLen = pos;
    return XM_OK;
}

} /* namespace */

/* ── 生命周期 ───────────────────────────────────────────────────────────── */

XmStatus XmBigReal_Release(XmBigReal v)
{
    FreeHandle(static_cast<XmBigRealOpaque*>(v));
    return XM_OK;
}

XmStatus XmBigReal_Copy(const XmBigReal v, XmBigReal* out)
{
    if ((v == nullptr) || (out == nullptr)) {
        return XM_BAD_PARAM;
    }
    const XmBigRealRep* src = &static_cast<XmBigRealOpaque*>(v)->rep;
    XmBigRealRep rep;
    rep.sign = src->sign;
    rep.prec = src->prec;
    rep.exp2 = src->exp2;
    rep.limbs = nullptr;
    rep.rnd = src->rnd;
    rep.degraded = src->degraded; /* 降级留痕随值携带（R5b） */
    const XmStatus st = xm::arith::XmI_BigRealMakeRep(src->sign, src->prec, src->exp2, src->rnd, src->limbs,
                                xm::arith::XmI_BigRealWords(src->prec), &rep);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    /* NOTE: `MakeRep` 把留痕置成「未降级」（构造点不继承）⇒ 副本必须在此**恢复**
     *       源值的留痕，否则「复制一个降级值」会把它洗成未降级（假陈述）。 */
    rep.degraded = src->degraded;
    return Publish(&rep, out);
}

XmStatus XmBigReal_New(int32_t prec_bits, XmRnd rnd, XmBigReal* out)
{
    if (out == nullptr) {
        return XM_BAD_PARAM;
    }
    if (prec_bits < xm::arith::kXmIBigRealMinPrec) {
        return XM_BAD_PARAM; /* 不变量 prec ≥ 2（04 篇 §2.1） */
    }
    if (!ValidRnd(static_cast<int32_t>(rnd))) {
        return XM_BAD_PARAM;
    }
    /* 降级：请求精度超过本构型上限 ⇒ 实际取上限（可预知降级） */
    const int32_t prec = (prec_bits > xm::arith::kXmIBigRealMaxPrec)
                             ? xm::arith::kXmIBigRealMaxPrec
                             : prec_bits;
    XmBigRealOpaque* handle = AllocHandle(prec);
    if (handle == nullptr) {
        return XM_OOM;
    }
    handle->rep.rnd = static_cast<int8_t>(rnd);
    handle->rep.degraded = (prec_bits > xm::arith::kXmIBigRealMaxPrec) ? 1 : 0;
    *out = handle;
    return XM_OK;
}

/* ── 精度与模式 ─────────────────────────────────────────────────────────── */

namespace {

/// 把值重新舍入到目标精度（就地；失败时值不变）
XmStatus ApplyPrec(XmBigReal v, int32_t precNew, int32_t rnd)
{
    XmBigRealOpaque* handle = static_cast<XmBigRealOpaque*>(v);
    XmBigRealRep* rep = &handle->rep;
    if (precNew == rep->prec) {
        rep->rnd = static_cast<int8_t>(rnd); /* 只换模式：值不变 */
        return XM_OK;
    }
#if XM_HAVE_MPFR
    /* ── MPFR 路径：按目标精度重新舍入（正确舍入；「未发生舍入」可判定）── */
    {
        xm::arith::XmI_MpfrResult mp;
        mp.rep.sign = 0;
        mp.rep.prec = precNew;
        mp.rep.exp2 = 0;
        mp.rep.limbs = nullptr;
        mp.rep.rnd = static_cast<int8_t>(rnd);
        mp.rep.degraded = 0;
        mp.exact = false;
        mp.absBound = 0.0;
        const XmStatus st = xm::arith::XmI_MpfrReround(rep, precNew, rnd, &mp);
        if (!XM_SUCCEEDED(st)) {
            return st; /* 失败：值不变（22 篇 §3.1） */
        }
        /* 提交：新尾数接管旧尾数（失败路径在此之前不改值） */
        if (rep->limbs != nullptr) {
            XmMem_Free(rep->limbs);
        }
        rep->sign = mp.rep.sign;
        rep->prec = mp.rep.prec;
        rep->exp2 = mp.rep.exp2;
        rep->limbs = mp.rep.limbs;
        rep->rnd = mp.rep.rnd;
        return XM_OK;
    }
#else
    /* 帧 = 当前的尾数（LSB 指数 = exp2 - prec） */
    XmI_BigRealFrame frame;
    xm::arith::XmI_BigRealFrameInit(&frame);
    const XmBigIntRep mant = MantView(rep);
    XmStatus st = xm::arith::XmI_BigRealCopyMag(&mant, kXmIBigRealFrameWords, &frame.mag);
    if (XM_SUCCEEDED(st)) {
        frame.lsbExp = rep->exp2 - rep->prec;
        frame.resSign = 0;
        XmI_BigRealRounded rounded;
        xm::arith::XmI_BigRealRoundedInit(&rounded);
        st = xm::arith::XmI_BigRealRoundFrame(&frame, precNew, DirFor(rnd, rep->sign), &rounded);
        if (XM_SUCCEEDED(st)) {
            XmBigRealRep next;
            next.sign = 0;
            next.prec = precNew;
            next.exp2 = 0;
            next.limbs = nullptr;
            next.rnd = static_cast<int8_t>(rnd);
            st = MakeRepFromRounded(rep->sign, precNew, rounded.exp2,
                                     static_cast<int8_t>(rnd), &rounded, &next);
            if (XM_SUCCEEDED(st)) {
                /* 提交：新尾数接管旧尾数（失败路径在此之前不改值） */
                if (rep->limbs != nullptr) {
                    XmMem_Free(rep->limbs);
                }
                rep->sign = next.sign;
                rep->prec = next.prec;
                rep->exp2 = next.exp2;
                rep->limbs = next.limbs;
                rep->rnd = next.rnd;
            }
        }
        xm::arith::XmI_BigRealRoundedReset(&rounded);
    }
    xm::arith::XmI_BigRealFrameReset(&frame);
    return st;
#endif /* XM_HAVE_MPFR */
}

} /* namespace */

XmStatus XmBigReal_SetPrec(XmBigReal v, int32_t prec_bits, XmRnd rnd)
{
    if (v == nullptr) {
        return XM_BAD_PARAM;
    }
    if (prec_bits < xm::arith::kXmIBigRealMinPrec) {
        return XM_BAD_PARAM;
    }
    if (!ValidRnd(static_cast<int32_t>(rnd))) {
        return XM_BAD_PARAM;
    }
    const int32_t prec = (prec_bits > xm::arith::kXmIBigRealMaxPrec)
                             ? xm::arith::kXmIBigRealMaxPrec
                             : prec_bits;
    const XmStatus st = ApplyPrec(v, prec, static_cast<int32_t>(rnd));
    if (!XM_SUCCEEDED(st)) {
        return st; /* 失败时值不变 ⇒ 留痕也不变 */
    }
    /* 降级留痕（R5b）：请求 > 上限 ⇒ 置位（此后误差界是 `{+inf,+inf}`）；
     *   请求 ≤ 上限（可满足）⇒ **清除** ⇒ 误差界回到有限档。 */
    static_cast<XmBigRealOpaque*>(v)->rep.degraded =
        (prec_bits > xm::arith::kXmIBigRealMaxPrec) ? 1 : 0;
    return XM_OK;
}

XmStatus XmBigReal_SetPrecExact(XmBigReal v, int32_t prec_bits, XmRnd rnd)
{
    if (v == nullptr) {
        return XM_BAD_PARAM;
    }
    if (prec_bits < xm::arith::kXmIBigRealMinPrec) {
        return XM_BAD_PARAM;
    }
    if (!ValidRnd(static_cast<int32_t>(rnd))) {
        return XM_BAD_PARAM;
    }
    if (prec_bits > xm::arith::kXmIBigRealMaxPrec) {
        return XM_UNSUPPORTED; /* 严格路径：达不到即失败（值不变） */
    }
    const XmStatus st = ApplyPrec(v, prec_bits, static_cast<int32_t>(rnd));
    if (!XM_SUCCEEDED(st)) {
        return st; /* 失败时值不变 ⇒ 留痕也不变 */
    }
    /* 精度**可满足** ⇒ 降级留痕**清除**（R5b）⇒ 误差界回到有限档。 */
    static_cast<XmBigRealOpaque*>(v)->rep.degraded = 0;
    return XM_OK;
}

XmStatus XmBigReal_GetPrec(const XmBigReal v, int32_t* prec_bits)
{
    if ((v == nullptr) || (prec_bits == nullptr)) {
        return XM_BAD_PARAM;
    }
    *prec_bits = static_cast<XmBigRealOpaque*>(v)->rep.prec;
    return XM_OK;
}

XmStatus XmBigReal_GetRnd(const XmBigReal v, int32_t* rnd)
{
    if ((v == nullptr) || (rnd == nullptr)) {
        return XM_BAD_PARAM;
    }
    *rnd = static_cast<int32_t>(static_cast<XmBigRealOpaque*>(v)->rep.rnd);
    return XM_OK;
}

XmStatus XmBigReal_MaxPrecision(int32_t* max_prec)
{
    if (max_prec == nullptr) {
        return XM_BAD_PARAM;
    }
    *max_prec = xm::arith::kXmIBigRealMaxPrec;
    return XM_OK;
}

XmStatus XmBigReal_Sign(const XmBigReal v, int32_t* sign)
{
    if ((v == nullptr) || (sign == nullptr)) {
        return XM_BAD_PARAM;
    }
    *sign = static_cast<int32_t>(static_cast<XmBigRealOpaque*>(v)->rep.sign);
    return XM_OK;
}

XmStatus XmBigReal_IsZero(const XmBigReal v, int32_t* is_zero)
{
    if ((v == nullptr) || (is_zero == nullptr)) {
        return XM_BAD_PARAM;
    }
    *is_zero = (static_cast<XmBigRealOpaque*>(v)->rep.sign == 0) ? 1 : 0;
    return XM_OK;
}

/* ── 算术 ───────────────────────────────────────────────────────────────── */

XmStatus XmBigReal_Add(const XmBigReal a, const XmBigReal b, XmRnd rnd, XmBigReal* out,
                        XmErrBound* err)
{
    return BinaryOp(XM_BIGREAL_OP_ADD, a, b, static_cast<int32_t>(rnd), out, err);
}

XmStatus XmBigReal_Sub(const XmBigReal a, const XmBigReal b, XmRnd rnd, XmBigReal* out,
                        XmErrBound* err)
{
    return BinaryOp(XM_BIGREAL_OP_SUB, a, b, static_cast<int32_t>(rnd), out, err);
}

XmStatus XmBigReal_Mul(const XmBigReal a, const XmBigReal b, XmRnd rnd, XmBigReal* out,
                        XmErrBound* err)
{
    return BinaryOp(XM_BIGREAL_OP_MUL, a, b, static_cast<int32_t>(rnd), out, err);
}

XmStatus XmBigReal_Div(const XmBigReal a, const XmBigReal b, XmRnd rnd, XmBigReal* out,
                        XmErrBound* err)
{
    return BinaryOp(XM_BIGREAL_OP_DIV, a, b, static_cast<int32_t>(rnd), out, err);
}

XmStatus XmBigReal_Cmp(const XmBigReal a, const XmBigReal b, int32_t* sign)
{
    if ((a == nullptr) || (b == nullptr) || (sign == nullptr)) {
        return XM_BAD_PARAM;
    }
    const XmBigRealRep* ra = &static_cast<XmBigRealOpaque*>(a)->rep;
    const XmBigRealRep* rb = &static_cast<XmBigRealOpaque*>(b)->rep;
    if (ra->sign != rb->sign) {
        *sign = (ra->sign > rb->sign) ? 1 : -1;
        return XM_OK;
    }
    if (ra->sign == 0) {
        *sign = 0;
        return XM_OK;
    }
#if XM_HAVE_MPFR
    /* MPFR 路径：按**数学值**精确比较（精度不同的两个操作数也可比较） */
    *sign = xm::arith::XmI_MpfrCmp(ra, rb);
    return XM_OK;
#else
    const XmBigIntRep ma = MantView(ra);
    const XmBigIntRep mb = MantView(rb);
    const int32_t cmp = xm::arith::XmI_BigRealCmpMag(&ma, ra->exp2 - ra->prec, ra->prec, &mb,
                                                      rb->exp2 - rb->prec, rb->prec);
    *sign = (ra->sign > 0) ? cmp : -cmp;
    return XM_OK;
#endif /* XM_HAVE_MPFR */
}

XmStatus XmBigReal_Neg(const XmBigReal a, XmBigReal* out)
{
    if ((a == nullptr) || (out == nullptr)) {
        return XM_BAD_PARAM;
    }
    const XmBigRealRep* src = &static_cast<XmBigRealOpaque*>(a)->rep;
    XmBigRealRep rep;
    rep.sign = 0;
    rep.prec = src->prec;
    rep.exp2 = src->exp2;
    rep.limbs = nullptr;
    rep.rnd = src->rnd;
    rep.degraded = src->degraded;
    const XmStatus st = xm::arith::XmI_BigRealMakeRep(static_cast<int8_t>(-src->sign), src->prec, src->exp2, src->rnd,
                                 src->limbs, xm::arith::XmI_BigRealWords(src->prec), &rep);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    rep.degraded = src->degraded; /* 降级留痕随值携带（R5b） */
    return Publish(&rep, out);
}

XmStatus XmBigReal_Abs(const XmBigReal a, XmBigReal* out)
{
    if ((a == nullptr) || (out == nullptr)) {
        return XM_BAD_PARAM;
    }
    const XmBigRealRep* src = &static_cast<XmBigRealOpaque*>(a)->rep;
    XmBigRealRep rep;
    rep.sign = 0;
    rep.prec = src->prec;
    rep.exp2 = src->exp2;
    rep.limbs = nullptr;
    rep.rnd = src->rnd;
    rep.degraded = src->degraded;
    const int8_t sign = (src->sign < 0) ? static_cast<int8_t>(-src->sign) : src->sign;
    const XmStatus st = xm::arith::XmI_BigRealMakeRep(sign, src->prec, src->exp2, src->rnd, src->limbs,
                                 xm::arith::XmI_BigRealWords(src->prec), &rep);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    rep.degraded = src->degraded; /* 降级留痕随值携带（R5b） */
    return Publish(&rep, out);
}

/* ── 文本化 ─────────────────────────────────────────────────────────────── */

XmStatus XmBigReal_ToStr(const XmBigReal v, char* buf, size_t cap, size_t* len)
{
    if ((v == nullptr) || (len == nullptr)) {
        return XM_BAD_PARAM;
    }
    if ((cap > 0) && (buf == nullptr)) {
        return XM_BAD_PARAM;
    }
    const XmBigRealRep* rep = &static_cast<XmBigRealOpaque*>(v)->rep;
    char* text = nullptr;
    size_t n = 0;
    const XmStatus st = BuildDecimal(rep, &text, &n);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    if (cap == 0) {
        *len = n; /* 容量查询：只报需求长度（不含结尾 '\0'） */
        XmMem_Free(text);
        return XM_OK;
    }
    if (cap < n) {
        *len = n; /* XM_OVERFLOW：写入需求长度 */
        XmMem_Free(text);
        return XM_OVERFLOW;
    }
    for (size_t i = 0; i < n; ++i) {
        buf[i] = text[i];
    }
    *len = n;
    XmMem_Free(text);
    return XM_OK;
}

/* ── 内部句柄构造（供 Convert.cpp 复用；所有权转移）──────────────────────── */

XmStatus xm::arith::XmI_BigRealMakeHandle(XmBigRealRep* rep, XmBigReal* out)
{
    if ((rep == nullptr) || (out == nullptr)) {
        return XM_BAD_PARAM;
    }
    void* raw = nullptr;
    if (!XM_SUCCEEDED(XmMem_Alloc(sizeof(XmBigRealOpaque), &raw))) {
        return XM_OOM;
    }
    XmBigRealOpaque* handle = static_cast<XmBigRealOpaque*>(raw);
    handle->rep.sign = rep->sign;
    handle->rep.prec = rep->prec;
    handle->rep.exp2 = rep->exp2;
    handle->rep.rnd = rep->rnd;
    handle->rep.degraded = rep->degraded; /* 降级留痕随句柄转移（R5b） */
    handle->rep.limbs = rep->limbs; /* 所有权转移 */
    rep->limbs = nullptr;
    *out = handle;
    return XM_OK;
}
