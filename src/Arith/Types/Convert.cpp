/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Convert.cpp
 *  模块:   arith（L0 精确与任意精度算术） / convert（跨类型转换）
 *  职责:   L0 四个精确值类型之间的跨类型转换实现（含与 f64 的互转）
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 转换点必须显式给舍入模式**（04 篇 §4.4 纪律 7）：本文件的每个转换入口
 *      都带 `XmRnd` 参数；**不存在**不带模式的重载（连「默认重载」都没有）⇒
 *      调用点永远看得见自己用的是哪个模式。
 *
 *      **R2 转换复用实数的帧与舍入内核**（`Arith/Internal/BigRealCore.hpp`）：
 *      「任意来源 → 目标精度」这条路径只有**一份**实现（帧 + 舍入）⇒ 不存在
 *      「整数转实数」与「实数转实数」两套舍入口径漂移的可能。
 *
 *      **R3 失败不写出参，被覆写的值在失败时不变**（22 篇 §3.1）：转换要么整体
 *      成功（值被替换 + err 被写），要么什么都不改。
 *
 *      **R4 值域外与能力边界分两档**：真值超出目标类型的可表示范围 ⇒
 *      `XM_DOMAIN`；幅值超出目标类型的**表示能力边界** ⇒ `XM_UNSUPPORTED`
 *      （04 篇 §4.3 纪律 5 第 5 条：两者必须可区分）。
 *
 *      **R5 误差界给三档（2026-10-24 rev2，M2 整改）**：① **未发生任何舍入** ⇒
 *      `{0, 0}`（**只**表示精确）；② 发生舍入且**精度未退化** ⇒ **有限绝对界**
 *      `{abs, 0}`（`abs` = 对齐截断残差上界 `2^帧LSB` ＋ 末步舍入上界
 *      `k·ulp(结果)`；两项相加才是总上界）；③ **精度退化**（该值曾被请求超过
 *      本构型上限的精度、实际按 53 位算）⇒ `{+inf, +inf}`（**误差界未知**）。
 *      ⇒ `err` 出参**必填**：传 NULL ⇒ `XM_BAD_PARAM`（03 篇 §8 范式 1 第 2 条）。
 *
 *      **R5b 「没有 XM_DOMAIN 路径」≠「恒精确」**：定标数的幅值单位数是 64 位整数
 *      ⇒ `|units| > 2^53` 时转 double **必然发生舍入** ⇒ 其 `err` 是**有限界**
 *      （第二档），**不是**恒 `{0,0}`。「无值域外分支」是**能力边界**的结果
 *      （真值必落在 double 的正规区间内），与「是否发生舍入」是两件事 ⇒ 两者
 *      不得互相推导。
 *
 *      **R6 次正规区间整体判域外**（与 `XmRational_ToDouble` 的既有口径一致）：
 *      真值落在次正规区间（含「舍入后为 0」）⇒ `XM_DOMAIN` ⇒ 同一数学量在两条
 *      转换路径上给出**同一个**结果（不允许一条给次正规数、另一条判域外）。
 *
 *      **R7 零有理数（0/1）是**合法**的值，不是「值域外」**（2026-10-25 rev3）：
 *      `XmBigReal_SetFromRational` 的除帧 `XmI_BigRealDivFrame` 的守卫是
 *      `if ((la == 0) || (lb == 0)) return XM_DOMAIN;`（`BigRealCore.hpp:493`）——
 *      它把**分子为零**也判成「值域外」（可它的注释写的是「除数为零」）⇒ 零有理数
 *      的数学值（0）会被真真地返回 `XM_DOMAIN`。**判零必须在**调用除帧**之前**做，
 *      且只改**调用点**：共享守卫被多条路径共用，改它会扩大 `retvallist --bidir`
 *      的可达集 ⇒ 污染另一道门禁的读数。零 ⇒ 结果是**精确**的 0（未发生任何舍入
 *      ⇒ `err = {0,0}`；精度退化时按 R5 的第三档给 `{+inf,+inf}`）。
 *
 *      **R8 舍入模式的入参权威要落到「句柄携带的模式」上**（2026-10-25 rev4，W-N4h
 *      补修）：修前，四个 `SetFrom*` 入口在写回结果时把**句柄自己原有的模式**
 *      （`handle->rep.rnd`）写进结果句柄 ⇒ ① **本次运算的舍入**本来就按**入参**
 *      `rnd` 走（`DirFor(rnd, …)`，未改动），但 ② **结果句柄携带的模式**留在旧值
 *      ⇒ `XmBigReal_GetRnd` 读出来**不是**本次入参 ⇒ **违反** `Convert.h` 盒式头
 *      **R7**（"结果句柄携带的模式恒等于该入参"）。⇒ 修法：**写回时一律用入参
 *      `rnd`**（`StoreRounded` 的 `rnd` 实参 ＋ 两条零值分支的 `zero.rnd`）⇒ 写回后
 *      `GetRnd` 恒等于入参。★ **失败不写出参**（22 篇 §3.1）：模式与值在**同一次
 *      提交**里写（`MakeRep` 失败 ⇒ 句柄一字未动）⇒ 失败路径**不改写**句柄
 *      （含模式）。★ 共享的 `XmI_BigRealDivFrame` 守卫**未动**（动它会扩大
 *      `retvallist --bidir` 的可达集 ⇒ 污染另一道门禁的读数）。
 *------------------------------------------------------------------------------
 *  依赖:   core/mem、core/status、core/precision、arith/convert、arith/bigint、
 *          arith/rational、arith/fixed、arith/bigreal、arith/internal/types、
 *          arith/internal/bigrealcore、arith/internal/arithnum
 *  导出:   XmBigReal_ToDouble、XmBigReal_SetFromDouble、XmFixed_ToDouble、
 *          XmBigReal_SetFromBigInt、XmBigReal_SetFromRational、
 *          XmBigReal_SetFromFixed、XmBigReal_ToBigInt、XmBigReal_ToRational、
 *          XmBigReal_ToFixed
 *  不变量: 失败路径不改写任何出参（含 err 与被覆写的值）
 *  线程:   confined（无全局可变状态；句柄由调用方独占）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-24  rev1  初版（W-L1：L0-Arith 跨类型转换族）
 *      2026-10-24  rev2  M1/M2/M3/M4 整改：9 个入口的 `err` 全部改**必填**
 *                    （NULL ⇒ `XM_BAD_PARAM`）；`XmBigReal_ToDouble` 与
 *                    `XmFixed_ToDouble` **新增** `err` 出参；误差界改**三档**；
 *                    **回退次正规支持**（次正规区间整体判域外，与
 *                    `XmRational_ToDouble` 同口径）
 *      2026-10-25  rev3  W-N4a 根因修复：`XmBigReal_SetFromRational` 增加**零分子**
 *                    前置判定（调用点）⇒ 零有理数（0/1）不再被误判 `XM_DOMAIN`，
 *                    改为返回**精确**的 0（`err = {0,0}`）；共享的
 *                    `XmI_BigRealDivFrame` 守卫**未动**
 *      2026-10-25  rev4  W-N4h 补修：四个 `SetFrom*` 入口（含两条零值分支）写回
 *                    结果时改用**入参** `rnd` ⇒ 结果句柄携带的模式**恒等于入参**
 *                    （`Convert.h` 盒式头 R7）；**舍入方向未变**（本来就按入参走）
 *                    ⇒ 公共面**零签名漂移**
 *============================================================================*/

#include "XMath/Arith/Convert.h"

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

/// double 的有效位精度（尾数位数，含隐含位）
constexpr int32_t kXmConvertDoubleDigits = 53;

/// double 的最小正规指数（无偏）：-1022
/// @note **次正规区间整体判域外**（R6）⇒ 本文件不再需要「最小次正规数指数」常量。
constexpr int64_t kXmConvertDoubleMinExp = -1022;

/// double 的最大指数（无偏）：1023
constexpr int64_t kXmConvertDoubleMaxExp = 1023;

/// 舍入模式是否合法
bool ValidRnd(int32_t rnd)
{
    return (rnd >= static_cast<int32_t>(XM_RND_NEAREST_EVEN)) &&
           (rnd <= static_cast<int32_t>(XM_RND_AWAY_FROM_ZERO));
}

/// 「模式 + 符号」⇒ 幅值舍入方向（与 BigReal.cpp 同口径）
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

/// 写误差界（**三档**：精确 `{0,0}` / 有限绝对界 `{abs,0}` / 退化未知 `{+inf,+inf}`）
/// @param[in] err      误差界出参（**必填**；调用方须先判非空）
/// @param[in] degraded 精度**退化**标志（请求 p > 53、实际按 53 位算）
/// @param[in] exact    本次计算是否**未发生任何舍入**
/// @param[in] absBound 有限绝对误差上界（第二档用）
void WriteErr(XmErrBound* err, bool degraded, bool exact, double absBound)
{
    xm::arith::XmI_WriteErrBound(err, degraded, exact, absBound);
}

/// 由实数的 Rep 造一个**只读**的尾数视图
XmBigIntRep MantView(const XmBigRealRep* rep)
{
    XmBigIntRep view;
    view.sign = 1;
    view.nlimbs = xm::arith::XmI_BigRealWords(rep->prec);
    view.limbs = rep->limbs;
    return view;
}

/// 把舍入产出写回实数句柄（就地；失败时句柄不变）
/// @param[in] rnd 本次操作的舍入模式（**入参**，唯一权威；R8）⇒ 写回后**句柄携带的
///                模式恒等于该入参**（`XmBigReal_GetRnd` 可复核；R7）
XmStatus StoreRounded(XmBigReal v, int8_t sign, int32_t prec, int8_t rnd,
                       const XmI_BigRealRounded* r)
{
    XmBigRealOpaque* handle = static_cast<XmBigRealOpaque*>(v);
    XmBigRealRep next;
    next.sign = 0;
    next.prec = prec;
    next.exp2 = 0;
    next.limbs = nullptr;
    next.rnd = rnd;
    const XmStatus st = xm::arith::XmI_BigRealMakeRep(sign, prec, r->exp2, rnd, r->mag.limbs,
                                                      r->mag.nlimbs, &next);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    if (handle->rep.limbs != nullptr) {
        XmMem_Free(handle->rep.limbs);
    }
    handle->rep.sign = next.sign;
    handle->rep.prec = next.prec;
    handle->rep.exp2 = next.exp2;
    handle->rep.limbs = next.limbs;
    handle->rep.rnd = next.rnd;
    return XM_OK;
}

/// 把尾数左移 bits 位到新缓冲（展开「值本身是整数」的场景）
XmStatus ShiftMagLeft(const XmBigIntRep* mag, int64_t bits, XmBigIntRep* out)
{
    const int32_t srcBits = xm::arith::XmI_BigIntBitLength(mag);
    const int64_t total = static_cast<int64_t>(srcBits) + bits;
    const int32_t words = static_cast<int32_t>((total + 63) / 64) + 1;
    const XmStatus st = xm::arith::XmI_BigRealCopyMag(mag, words, out);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    xm::arith::XmI_BigRealShiftLeft(out, static_cast<int32_t>(bits));
    return XM_OK;
}

/// 由「尾数 + 帧 LSB 指数」按模式取整成**整数幅值**
/// @param[in]  mag    尾数（幅值）
/// @param[in]  lsbExp 尾数 LSB 的二进制指数：值 = mag × 2^lsbExp（**要求 ≤ 0**）
/// @param[in]  rnd    取整模式（XM_RND_* 之一）
/// @param[in]  sign   值的符号（定向模式的语义按**值**定义 ⇒ 需要符号）
/// @param[out] outMag 整数幅值（新分配的尾数；调用方负责释放）
/// @param[out] exact  原值是否**本来就是整数**（⇒ 未发生任何舍入）
XmStatus RoundFrameToInt(const XmBigIntRep* mag, int64_t lsbExp, int32_t rnd, int8_t sign,
                         XmBigIntRep* outMag, bool* exact)
{
    const int32_t k = (lsbExp < 0) ? static_cast<int32_t>(-lsbExp) : 0;
    bool hasFraction = false;
    XmStatus st = xm::arith::XmI_BigRealCopyShiftRight(mag, k, kXmIBigRealFrameWords, outMag,
                                                        &hasFraction);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    *exact = !hasFraction;

    /* 定向 / 就近的取整判定 */
    bool roundAway = false; /* 幅值是否需要 +1 */
    if (k == 0) {
        roundAway = false; /* 本来就是整数 */
    } else if (rnd == static_cast<int32_t>(XM_RND_TOWARD_ZERO)) {
        roundAway = false;
    } else if (rnd == static_cast<int32_t>(XM_RND_AWAY_FROM_ZERO)) {
        roundAway = hasFraction;
    } else if (rnd == static_cast<int32_t>(XM_RND_TOWARD_POS)) {
        roundAway = hasFraction && (sign > 0);
    } else if (rnd == static_cast<int32_t>(XM_RND_TOWARD_NEG)) {
        roundAway = hasFraction && (sign < 0);
    } else {
        /* 就近：中点取偶 */
        const bool halfBit = xm::arith::XmI_BigRealBitAt(mag, k - 1);
        if (!halfBit) {
            roundAway = false;
        } else {
            const bool restNonZero = xm::arith::XmI_BigRealAnyLowBits(mag, k - 1);
            if (restNonZero) {
                roundAway = true;
            } else {
                /* 恰在中点 ⇒ 取偶（整数部分为奇数时 +1） */
                roundAway = xm::arith::XmI_BigRealBitAt(mag, k);
            }
        }
    }

    if (roundAway) {
        XmBigIntRep one = xm::arith::XmI_BigIntEmptyRep();
        XmBigIntRep sum = xm::arith::XmI_BigIntEmptyRep();
        st = xm::arith::XmI_BigRealMakeMagU64(1ULL, 1, &one);
        if (XM_SUCCEEDED(st)) {
            st = xm::arith::XmI_BigIntAddMag(outMag, &one, &sum);
        }
        xm::arith::XmI_BigIntReset(&one);
        if (!XM_SUCCEEDED(st)) {
            xm::arith::XmI_BigIntReset(outMag);
            return st;
        }
        xm::arith::XmI_BigIntMove(outMag, &sum);
    }
    return XM_OK;
}

/// 由 double 的位型拆出「尾数 + 帧 LSB 指数」（正规数与次正规数都覆盖）
/// @param[out] mag     53 位尾数（新分配的 Rep；调用方负责释放）
/// @param[out] lsbExp  尾数 LSB 的二进制指数：值 = mag × 2^lsbExp
/// @param[out] sign    符号（-1 / +1）
/// @return XM_OK 成功；XM_DOMAIN x 是 ±Inf（值域外）。
XmStatus SplitDouble(double x, XmBigIntRep* mag, int64_t* lsbExp, int8_t* sign)
{
    const uint64_t bits = std::bit_cast<uint64_t>(x);
    *sign = ((bits >> 63) != 0ULL) ? -1 : 1;
    const int64_t biased = static_cast<int64_t>((bits >> 52) & 0x7FFULL);
    const uint64_t frac = bits & 0x000FFFFFFFFFFFFFULL;
    if (biased == 0x7FF) {
        return XM_DOMAIN; /* ±Inf（NaN 由调用方先判掉） */
    }
    uint64_t mant = 0ULL;
    int64_t exp = 0;
    if (biased == 0) {
        /* 次正规数：值 = frac × 2^-1074 ⇒ 把尾数左移到最高位 */
        if (frac == 0ULL) {
            mant = 0ULL;
            exp = 0;
        } else {
            int32_t top = 51;
            while (((frac >> top) & 1ULL) == 0ULL) {
                --top;
            }
            mant = frac << (52 - top);
            exp = static_cast<int64_t>(top) - 1074;
        }
    } else {
        mant = frac | 0x0010000000000000ULL;
        exp = biased - 1023;
    }
    *lsbExp = (mant == 0ULL) ? 0 : (exp - 52); /* 尾数 53 位 ⇒ LSB 指数 = exp - 52 */
    return xm::arith::XmI_BigRealMakeMagU64(mant, 1, mag);
}

/// 由「53 位尾数 + 指数」组装 double（不做舍入；调用方保证已在目标精度上）
double AssembleDouble(const XmBigIntRep* mag, int64_t exp2, int8_t sign)
{
    if (xm::arith::XmI_BigIntBitLength(mag) == 0) {
        return 0.0; /* 正零 */
    }
    const uint64_t mant = mag->limbs[0] & 0x000FFFFFFFFFFFFFULL;
    const uint64_t biased = static_cast<uint64_t>(exp2 - 1 + 1023);
    uint64_t bits = (biased << 52) | mant;
    if (sign < 0) {
        bits |= 0x8000000000000000ULL;
    }
    return std::bit_cast<double>(bits);
}


#if XM_HAVE_MPFR

/// MPFR 路径的产出初始化（避免逐字段重复；**degraded 恒 0**：与回退路径一致）
void InitMpfrResult(xm::arith::XmI_MpfrResult* r, int32_t prec, int8_t rnd)
{
    r->rep.sign = 0;
    r->rep.prec = prec;
    r->rep.exp2 = 0;
    r->rep.limbs = nullptr;
    r->rep.rnd = rnd;
    r->rep.degraded = 0;
    r->exact = false;
    r->absBound = 0.0;
}

/// 把 MPFR 后端的产出**接管**进实数句柄（就地；所有权转移）
void StoreMpfr(XmBigReal v, const xm::arith::XmI_MpfrResult* r)
{
    XmBigRealOpaque* handle = static_cast<XmBigRealOpaque*>(v);
    if (handle->rep.limbs != nullptr) {
        XmMem_Free(handle->rep.limbs);
    }
    handle->rep.sign = r->rep.sign;
    handle->rep.prec = r->rep.prec;
    handle->rep.exp2 = r->rep.exp2;
    handle->rep.limbs = r->rep.limbs;
    handle->rep.rnd = r->rep.rnd;
}

/// 实数 → f64（MPFR 路径：正确舍入到 53 位 ⇒ 组装 double）
XmStatus MpfrToDouble(const XmBigReal v, XmRnd rnd, double* out, XmErrBound* err)
{
    if ((v == nullptr) || (out == nullptr) || (err == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (!ValidRnd(static_cast<int32_t>(rnd))) {
        return XM_BAD_PARAM;
    }
    const XmBigRealRep* rep = &static_cast<XmBigRealOpaque*>(v)->rep;
    if (rep->sign == 0) {
        *out = 0.0;
        WriteErr(err, rep->degraded != 0, true, 0.0);
        return XM_OK;
    }
    /* 值域外：上溢 / 次正规区间（与回退路径同口径，R6） */
    if (rep->exp2 > (kXmConvertDoubleMaxExp + 1)) {
        return XM_DOMAIN;
    }
    if (rep->exp2 < (kXmConvertDoubleMinExp + 1)) {
        return XM_DOMAIN;
    }
    xm::arith::XmI_MpfrResult r53;
    InitMpfrResult(&r53, kXmConvertDoubleDigits, static_cast<int8_t>(rnd));
    XmStatus st = xm::arith::XmI_MpfrReround(rep, kXmConvertDoubleDigits,
                                              static_cast<int32_t>(rnd), &r53);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    /* 舍入后的指数仍可能越界（进位）⇒ 再判一次 */
    if ((r53.rep.exp2 > (kXmConvertDoubleMaxExp + 1)) ||
        (r53.rep.exp2 < (kXmConvertDoubleMinExp + 1))) {
        XmMem_Free(r53.rep.limbs);
        r53.rep.limbs = nullptr;
        return XM_DOMAIN;
    }
    XmBigIntRep m53;
    m53.sign = 1;
    m53.nlimbs = xm::arith::XmI_BigRealWords(kXmConvertDoubleDigits);
    m53.limbs = r53.rep.limbs;
    *out = AssembleDouble(&m53, r53.rep.exp2, r53.rep.sign);
    double absBound = 0.0;
    if (!r53.exact) {
        const double ulp = xm::arith::XmI_Pow2Int(
            r53.rep.exp2 - static_cast<int64_t>(kXmConvertDoubleDigits));
        absBound = xm::arith::XmI_RoundFactor(rnd) * ulp;
    }
    XmMem_Free(r53.rep.limbs);
    r53.rep.limbs = nullptr;
    WriteErr(err, rep->degraded != 0, r53.exact, absBound);
    return XM_OK;
}

/// f64 → 实数（MPFR 路径：double 精确装载 ⇒ 按目标精度舍入）
XmStatus MpfrSetFromDouble(XmBigReal v, double x, XmRnd rnd, XmErrBound* err)
{
    if ((v == nullptr) || (err == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (!ValidRnd(static_cast<int32_t>(rnd))) {
        return XM_BAD_PARAM;
    }
    if (Xm_IsNaN(x)) {
        return XM_BAD_PARAM; /* NaN 入参判坏参数（03 篇 §5.1） */
    }
    if (!Xm_IsFinite(x)) {
        return XM_DOMAIN; /* ±Inf：值域外 */
    }
    const XmBigRealOpaque* handle = static_cast<XmBigRealOpaque*>(v);
    const int32_t prec = handle->rep.prec;
    xm::arith::XmI_MpfrResult r;
    InitMpfrResult(&r, prec, static_cast<int8_t>(rnd));
    const XmStatus st = xm::arith::XmI_MpfrFromDouble(x, prec, static_cast<int32_t>(rnd), &r);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    StoreMpfr(v, &r);
    WriteErr(err, handle->rep.degraded != 0, r.exact, r.absBound);
    return XM_OK;
}

/// 整数 → 实数（MPFR 路径）
XmStatus MpfrSetFromBigInt(XmBigReal v, const XmBigInt src, XmRnd rnd, XmErrBound* err)
{
    if ((v == nullptr) || (src == nullptr) || (err == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (!ValidRnd(static_cast<int32_t>(rnd))) {
        return XM_BAD_PARAM;
    }
    const XmBigRealOpaque* handle = static_cast<XmBigRealOpaque*>(v);
    const int32_t prec = handle->rep.prec;
    const XmBigIntRep* srep = &static_cast<XmBigIntOpaque*>(src)->rep;
    xm::arith::XmI_MpfrResult r;
    InitMpfrResult(&r, prec, static_cast<int8_t>(rnd));
    const XmStatus st = xm::arith::XmI_MpfrFromMag(srep, 0, prec, static_cast<int32_t>(rnd), &r);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    StoreMpfr(v, &r);
    WriteErr(err, handle->rep.degraded != 0, r.exact, r.absBound);
    return XM_OK;
}

/// 有理数 → 实数（MPFR 路径：正确舍入的商）
XmStatus MpfrSetFromRational(XmBigReal v, const XmRational src, XmRnd rnd, XmErrBound* err)
{
    if ((v == nullptr) || (src == nullptr) || (err == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (!ValidRnd(static_cast<int32_t>(rnd))) {
        return XM_BAD_PARAM;
    }
    const XmBigRealOpaque* handle = static_cast<XmBigRealOpaque*>(v);
    const int32_t prec = handle->rep.prec;
    XmBigInt num = nullptr;
    XmBigInt den = nullptr;
    XmStatus st = XmRational_NumDen(src, &num, &den);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    const XmBigIntRep* nrep = &static_cast<XmBigIntOpaque*>(num)->rep;
    const XmBigIntRep* drep = &static_cast<XmBigIntOpaque*>(den)->rep;
    xm::arith::XmI_MpfrResult r;
    InitMpfrResult(&r, prec, static_cast<int8_t>(rnd));
    st = xm::arith::XmI_MpfrFromRatio(nrep, drep, prec, static_cast<int32_t>(rnd), &r);
    XmBigInt_Release(num);
    XmBigInt_Release(den);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    StoreMpfr(v, &r);
    WriteErr(err, handle->rep.degraded != 0, r.exact, r.absBound);
    return XM_OK;
}

/// 定标数 → 实数（MPFR 路径：值 = 单位数 × 2^-frac_bits）
XmStatus MpfrSetFromFixed(XmBigReal v, const XmFixed src, XmRnd rnd, XmErrBound* err)
{
    if ((v == nullptr) || (err == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (!ValidRnd(static_cast<int32_t>(rnd))) {
        return XM_BAD_PARAM;
    }
    const XmBigRealOpaque* handle = static_cast<XmBigRealOpaque*>(v);
    const int32_t prec = handle->rep.prec;
    int64_t units = 0;
    int32_t fracBits = 0;
    int32_t sign = 0;
    XmStatus st = XmFixed_Units(src, &units);
    if (XM_SUCCEEDED(st)) {
        st = XmFixed_FracBits(src, &fracBits);
    }
    if (XM_SUCCEEDED(st)) {
        st = XmFixed_Sign(src, &sign);
    }
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    uint64_t words[1];
    words[0] = (units < 0) ? (~static_cast<uint64_t>(units) + 1ULL)
                            : static_cast<uint64_t>(units);
    XmBigIntRep mag;
    mag.sign = (sign < 0) ? -1 : 1;
    mag.nlimbs = 1;
    mag.limbs = words;
    xm::arith::XmI_MpfrResult r;
    InitMpfrResult(&r, prec, static_cast<int8_t>(rnd));
    st = xm::arith::XmI_MpfrFromMag(&mag, -static_cast<int64_t>(fracBits), prec,
                                    static_cast<int32_t>(rnd), &r);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    StoreMpfr(v, &r);
    WriteErr(err, handle->rep.degraded != 0, r.exact, r.absBound);
    return XM_OK;
}

/// 实数 → 整数（MPFR 路径：按模式取整到整数网格）
XmStatus MpfrToBigInt(const XmBigReal v, XmRnd rnd, XmBigInt* out, XmErrBound* err)
{
    if ((v == nullptr) || (out == nullptr) || (err == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (!ValidRnd(static_cast<int32_t>(rnd))) {
        return XM_BAD_PARAM;
    }
    const XmBigRealRep* rep = &static_cast<XmBigRealOpaque*>(v)->rep;
    if (rep->sign == 0) {
        XmBigIntRep zero = xm::arith::XmI_BigIntEmptyRep();
        const XmStatus st = xm::arith::XmI_BigIntMakeHandle(&zero, out);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        WriteErr(err, rep->degraded != 0, true, 0.0);
        return XM_OK;
    }
    XmBigIntRep intMag = xm::arith::XmI_BigIntEmptyRep();
    bool exact = false;
    const XmStatus st = xm::arith::XmI_MpfrToIntMag(rep, 0, static_cast<int32_t>(rnd), &intMag,
                                                    &exact);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    const int32_t bits = xm::arith::XmI_BigIntBitLength(&intMag);
    xm::arith::XmI_BigIntNormalize(&intMag);
    intMag.sign = (bits == 0) ? 0 : rep->sign;
    const XmStatus pub = xm::arith::XmI_BigIntMakeHandle(&intMag, out);
    if (!XM_SUCCEEDED(pub)) {
        xm::arith::XmI_BigIntReset(&intMag);
        return pub;
    }
    WriteErr(err, rep->degraded != 0, exact, 1.0);
    return XM_OK;
}

/// 实数 → 有理数（MPFR 路径：约分后的分子 / 分母各 ≤ 64 位，否则判能力边界）
XmStatus MpfrToRational(const XmBigReal v, XmRnd rnd, XmRational* out, XmErrBound* err)
{
    if ((v == nullptr) || (out == nullptr) || (err == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (!ValidRnd(static_cast<int32_t>(rnd))) {
        return XM_BAD_PARAM;
    }
    const XmBigRealRep* rep = &static_cast<XmBigRealOpaque*>(v)->rep;
    if (rep->sign == 0) {
        XmRational zero = nullptr;
        const XmStatus st = XmRational_FromInts(0, 1, &zero);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        *out = zero;
        WriteErr(err, rep->degraded != 0, true, 0.0);
        return XM_OK;
    }
    const int32_t words = xm::arith::XmI_BigRealWords(rep->prec);
    /* 尾数尾部的零（分子 = 尾数 >> twos） */
    int32_t twos = 0;
    bool zeroTail = true;
    for (int32_t i = 0; i < words; ++i) {
        const uint64_t w = rep->limbs[i];
        if (w == 0ULL) {
            twos += 64;
            continue;
        }
        zeroTail = false;
        uint64_t t = w;
        while ((t & 1ULL) == 0ULL) {
            t >>= 1;
            ++twos;
        }
        break;
    }
    if (zeroTail) {
        return XM_NUMERIC; /* 不变量破缺（尾数恒非零） */
    }
    const int32_t numBits = rep->prec - twos;
    if (numBits > xm::arith::kXmIRationalMaxBits) {
        return XM_UNSUPPORTED; /* 分子位数超出有理数的幅值边界 */
    }
    /* 取尾数的 [twos, twos + numBits) 位（numBits ≤ 64 ⇒ 至多跨两个字） */
    const int32_t w = twos / 64;
    const int32_t b = twos % 64;
    const uint64_t lo = rep->limbs[w];
    const uint64_t hi = (w + 1 < words) ? rep->limbs[w + 1] : 0ULL;
    const uint64_t win = (b == 0) ? lo : ((lo >> b) | (hi << (64 - b)));
    const uint64_t num = (numBits == 64) ? win : (win & ((1ULL << numBits) - 1ULL));
    const int64_t d = static_cast<int64_t>(rep->prec) - rep->exp2;
    if (d > static_cast<int64_t>(xm::arith::kXmIRationalMaxBits)) {
        return XM_UNSUPPORTED;
    }
    if ((d < 0) && ((-d) > static_cast<int64_t>(xm::arith::kXmIRationalMaxBits))) {
        return XM_UNSUPPORTED;
    }
    XmBigIntRep numRep = xm::arith::XmI_BigIntEmptyRep();
    XmBigIntRep denRep = xm::arith::XmI_BigIntEmptyRep();
    XmStatus st = xm::arith::XmI_BigRealMakeMagU64(num, 1, &numRep);
    const int64_t extra = rep->exp2 - static_cast<int64_t>(rep->prec) + twos;
    if (XM_SUCCEEDED(st) && (extra > 0)) {
        XmBigIntRep shifted = xm::arith::XmI_BigIntEmptyRep();
        st = xm::arith::XmI_BigRealCopyMag(&numRep, 2, &shifted);
        if (XM_SUCCEEDED(st)) {
            xm::arith::XmI_BigRealShiftLeft(&shifted, static_cast<int32_t>(extra));
            xm::arith::XmI_BigIntMove(&numRep, &shifted);
        }
    }
    const int64_t denExp = (d > 0) ? (d - twos) : 0;
    if (XM_SUCCEEDED(st)) {
        st = xm::arith::XmI_BigRealMakeMagU64(1ULL, 1, &denRep);
        if (XM_SUCCEEDED(st) && (denExp > 0)) {
            xm::arith::XmI_BigRealShiftLeft(&denRep, static_cast<int32_t>(denExp));
        }
    }
    if (!XM_SUCCEEDED(st)) {
        xm::arith::XmI_BigIntReset(&numRep);
        xm::arith::XmI_BigIntReset(&denRep);
        return st;
    }
    if ((xm::arith::XmI_BigIntBitLength(&numRep) > xm::arith::kXmIRationalMaxBits) ||
        (xm::arith::XmI_BigIntBitLength(&denRep) > xm::arith::kXmIRationalMaxBits)) {
        xm::arith::XmI_BigIntReset(&numRep);
        xm::arith::XmI_BigIntReset(&denRep);
        return XM_UNSUPPORTED;
    }
    numRep.sign = rep->sign;
    xm::arith::XmI_BigIntNormalize(&numRep);
    xm::arith::XmI_BigIntNormalize(&denRep);
    XmBigInt numHandle = nullptr;
    XmBigInt denHandle = nullptr;
    st = xm::arith::XmI_BigIntMakeHandle(&numRep, &numHandle);
    if (XM_SUCCEEDED(st)) {
        st = xm::arith::XmI_BigIntMakeHandle(&denRep, &denHandle);
    }
    if (!XM_SUCCEEDED(st)) {
        XmBigInt_Release(numHandle);
        XmBigInt_Release(denHandle);
        xm::arith::XmI_BigIntReset(&numRep);
        xm::arith::XmI_BigIntReset(&denRep);
        return st;
    }
    st = XmRational_FromBigInts(numHandle, denHandle, out);
    XmBigInt_Release(numHandle);
    XmBigInt_Release(denHandle);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    WriteErr(err, rep->degraded != 0, true, 0.0); /* 恒精确（二进有理数 → 有理数） */
    return XM_OK;
}

/// 实数 → 定标数（MPFR 路径：单位数 = round(值 × 2^frac_bits)）
XmStatus MpfrToFixed(const XmBigReal v, int32_t frac_bits, XmRnd rnd, XmFixed* out,
                     XmErrBound* err)
{
    if ((v == nullptr) || (out == nullptr) || (err == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (!ValidRnd(static_cast<int32_t>(rnd))) {
        return XM_BAD_PARAM;
    }
    if ((frac_bits < 0) || (frac_bits > xm::arith::kXmIFixedMaxFracBits)) {
        return XM_UNSUPPORTED; /* 定标数的小数位边界（能力边界） */
    }
    const XmBigRealRep* rep = &static_cast<XmBigRealOpaque*>(v)->rep;
    if (rep->sign == 0) {
        XmFixed zero = nullptr;
        const XmStatus st = XmFixed_New(frac_bits, &zero);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        *out = zero;
        WriteErr(err, rep->degraded != 0, true, 0.0);
        return XM_OK;
    }
    XmBigIntRep intMag = xm::arith::XmI_BigIntEmptyRep();
    bool exact = false;
    XmStatus st = xm::arith::XmI_MpfrToIntMag(rep, static_cast<int64_t>(frac_bits),
                                               static_cast<int32_t>(rnd), &intMag, &exact);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    if (xm::arith::XmI_BigIntBitLength(&intMag) > 63) {
        xm::arith::XmI_BigIntReset(&intMag);
        return XM_NUMERIC; /* 幅值装不下（溢出可检测，不饱和） */
    }
    const uint64_t mag =
        (xm::arith::XmI_BigIntBitLength(&intMag) == 0) ? 0ULL : intMag.limbs[0];
    xm::arith::XmI_BigIntReset(&intMag);
    const int64_t units =
        (rep->sign < 0) ? -static_cast<int64_t>(mag) : static_cast<int64_t>(mag);
    XmFixed fixed = nullptr;
    st = XmFixed_FromUnits(units, frac_bits, &fixed);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    *out = fixed;
    WriteErr(err, rep->degraded != 0, exact,
             xm::arith::XmI_Pow2Int(-static_cast<int64_t>(frac_bits)));
    return XM_OK;
}

#endif /* XM_HAVE_MPFR */

} /* namespace */

/* ── 实数 ↔ f64 ──────────────────────────────────────────────────────────── */

XmStatus XmBigReal_ToDouble(const XmBigReal v, XmRnd rnd, double* out, XmErrBound* err)
{
#if XM_HAVE_MPFR
    return MpfrToDouble(v, rnd, out, err);
#endif
    /* `err` 是**必填**出参（03 篇 §8 范式 1 第 2 条 / §3.3）：不传即坏参数。 */
    if ((v == nullptr) || (out == nullptr) || (err == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (!ValidRnd(static_cast<int32_t>(rnd))) {
        return XM_BAD_PARAM;
    }
    const XmBigRealRep* rep = &static_cast<XmBigRealOpaque*>(v)->rep;
    if (rep->sign == 0) {
        *out = 0.0; /* 正零 */
        WriteErr(err, rep->degraded != 0, true, 0.0); /* 零 ⇒ 精确 */
        return XM_OK;
    }
    /* 值域外：**上溢**（最高位指数 > 1023）或**下溢**（真值落在**次正规区间**，
     *       含「舍入后为 0」）⇒ 次正规区间**整体判域外**（与 `XmRational_ToDouble`
     *       的既有口径一致 ⇒ 同一数学量在两条路径上给出同一个结果）。 */
    if (rep->exp2 > (kXmConvertDoubleMaxExp + 1)) {
        return XM_DOMAIN;
    }
    if (rep->exp2 < (kXmConvertDoubleMinExp + 1)) {
        return XM_DOMAIN; /* 次正规区间（含下溢）：值域外 */
    }

    /* 舍入到 double 的 53 位（与实数内部同一套帧 + 舍入内核，R2） */
    XmI_BigRealFrame frame;
    xm::arith::XmI_BigRealFrameInit(&frame);
    const XmBigIntRep mant = MantView(rep);
    XmStatus st = xm::arith::XmI_BigRealCopyMag(&mant, kXmIBigRealFrameWords, &frame.mag);
    if (XM_SUCCEEDED(st)) {
        frame.lsbExp = rep->exp2 - rep->prec;
        frame.resSign = 0;
        XmI_BigRealRounded rounded;
        xm::arith::XmI_BigRealRoundedInit(&rounded);
        st = xm::arith::XmI_BigRealRoundFrame(&frame, kXmConvertDoubleDigits,
                                              DirFor(static_cast<int32_t>(rnd), rep->sign),
                                              &rounded);
        if (XM_SUCCEEDED(st)) {
            /* 进位越界（2^1024）⇒ 上溢 ⇒ 值域外（**不静默产出 Inf**） */
            if (rounded.exp2 > (kXmConvertDoubleMaxExp + 1)) {
                st = XM_DOMAIN;
            } else if (rounded.exp2 < (kXmConvertDoubleMinExp + 1)) {
                st = XM_DOMAIN; /* 舍入后落进次正规区间 ⇒ 值域外 */
            } else {
                *out = AssembleDouble(&rounded.mag, rounded.exp2, rep->sign);
                /* 误差界（第二档）：末步舍入的上界 = `k·ulp(结果)`（本路径的帧
                 *   **无对齐截断** ⇒ 残差项为 0；`ulp` = `2^(exp2 − 53)`）。 */
                const bool exact = rounded.exact;
                double absBound = 0.0;
                if (!exact) {
                    const double ulp = xm::arith::XmI_Pow2Int(
                        rounded.exp2 - static_cast<int64_t>(kXmConvertDoubleDigits));
                    absBound = xm::arith::XmI_RoundFactor(rnd) * ulp;
                }
                WriteErr(err, rep->degraded != 0, exact, absBound);
            }
        }
        xm::arith::XmI_BigRealRoundedReset(&rounded);
    }
    xm::arith::XmI_BigRealFrameReset(&frame);
    return st;
}

XmStatus XmBigReal_SetFromDouble(XmBigReal v, double x, XmRnd rnd, XmErrBound* err)
{
#if XM_HAVE_MPFR
    return MpfrSetFromDouble(v, x, rnd, err);
#endif
    /* `err` 是**必填**出参（03 篇 §8 范式 1 第 2 条 / §3.3）：不传即坏参数。 */
    if ((v == nullptr) || (err == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (!ValidRnd(static_cast<int32_t>(rnd))) {
        return XM_BAD_PARAM;
    }
    if (Xm_IsNaN(x)) {
        return XM_BAD_PARAM; /* NaN 入参判坏参数（03 篇 §5.1） */
    }
    const XmBigRealOpaque* handle = static_cast<XmBigRealOpaque*>(v);
    const int32_t prec = handle->rep.prec;

    XmBigIntRep mag = xm::arith::XmI_BigIntEmptyRep();
    int64_t lsbExp = 0;
    int8_t sign = 1;
    XmStatus st = SplitDouble(x, &mag, &lsbExp, &sign);
    if (!XM_SUCCEEDED(st)) {
        return st; /* ±Inf ⇒ 值域外 */
    }

    XmI_BigRealFrame frame;
    xm::arith::XmI_BigRealFrameInit(&frame);
    xm::arith::XmI_BigIntMove(&frame.mag, &mag);
    st = XM_OK;
    bool exact = false;
    double absBound = 0.0;
    if (XM_SUCCEEDED(st)) {
        frame.lsbExp = lsbExp;
        frame.resSign = 0;
        XmI_BigRealRounded rounded;
        xm::arith::XmI_BigRealRoundedInit(&rounded);
        st = xm::arith::XmI_BigRealRoundFrame(&frame, prec,
                                              DirFor(static_cast<int32_t>(rnd), sign), &rounded);
        if (XM_SUCCEEDED(st)) {
            exact = rounded.exact;
            if (!exact) {
                /* 末步舍入的上界 = `k·ulp_p(结果)`（本路径**无对齐截断** ⇒ 残差项 0；
                 *   `ulp_p` = `2^(exp2 − prec)`）。 */
                const double ulpP = xm::arith::XmI_Pow2Int(
                    rounded.exp2 - static_cast<int64_t>(prec));
                absBound = xm::arith::XmI_RoundFactor(rnd) * ulpP;
            }
            const int8_t outSign =
                (xm::arith::XmI_BigIntBitLength(&rounded.mag) == 0) ? 0 : sign;
            st = StoreRounded(v, outSign, prec, static_cast<int8_t>(rnd), &rounded);
        }
        xm::arith::XmI_BigRealRoundedReset(&rounded);
    }
    xm::arith::XmI_BigRealFrameReset(&frame);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    /* 误差界（03 篇 §3.1）：精确 ⇒ `{0,0}`；舍入 ⇒ 有限绝对界；退化 ⇒ 未知。
     *   ⚠ double 的 53 位在本构型（p ≤ 53）下**恒精确** ⇒ 本入口落在第一档；
     *   p < 53 时**可能**发生舍入 ⇒ 落在第二档。 */
    WriteErr(err, handle->rep.degraded != 0, exact, absBound);
    return XM_OK;
}

XmStatus XmFixed_ToDouble(const XmFixed v, XmRnd rnd, double* out, XmErrBound* err)
{
    /* `err` 是**必填**出参（03 篇 §8 范式 1 第 2 条 / §3.3）：不传即坏参数。 */
    if ((v == nullptr) || (out == nullptr) || (err == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (!ValidRnd(static_cast<int32_t>(rnd))) {
        return XM_BAD_PARAM;
    }
    int64_t units = 0;
    int32_t fracBits = 0;
    int32_t sign = 0;
    XmStatus st = XmFixed_Units(v, &units);
    if (XM_SUCCEEDED(st)) {
        st = XmFixed_FracBits(v, &fracBits);
    }
    if (XM_SUCCEEDED(st)) {
        st = XmFixed_Sign(v, &sign);
    }
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    if (units == 0) {
        *out = 0.0;
        WriteErr(err, false, true, 0.0); /* 零 ⇒ 精确（定标数没有降级的概念） */
        return XM_OK;
    }
    /* 值 = |units| × 2^-frac_bits ⇒ 帧的 LSB 指数 = -frac_bits */
    const uint64_t mag = (units < 0) ? (~static_cast<uint64_t>(units) + 1ULL)
                                      : static_cast<uint64_t>(units);
    XmI_BigRealFrame frame;
    xm::arith::XmI_BigRealFrameInit(&frame);
    st = xm::arith::XmI_BigRealMakeMagU64(mag, 1, &frame.mag);
    if (XM_SUCCEEDED(st)) {
        frame.lsbExp = -static_cast<int64_t>(fracBits);
        frame.resSign = 0;
        XmI_BigRealRounded rounded;
        xm::arith::XmI_BigRealRoundedInit(&rounded);
        st = xm::arith::XmI_BigRealRoundFrame(&frame, kXmConvertDoubleDigits,
                                              DirFor(static_cast<int32_t>(rnd),
                                                     static_cast<int8_t>(sign)),
                                              &rounded);
        if (XM_SUCCEEDED(st)) {
            *out = AssembleDouble(&rounded.mag, rounded.exp2, static_cast<int8_t>(sign));
            /* 误差界（第二档）：`|units| ≤ 2^53` ⇒ 无舍入 ⇒ 第一档 `{0,0}`；
             *   否则**发生舍入** ⇒ `abs = k·ulp(结果)`（本路径**无对齐截断**）。 */
            const bool exact = rounded.exact;
            double absBound = 0.0;
            if (!exact) {
                const double ulp = xm::arith::XmI_Pow2Int(
                    rounded.exp2 - static_cast<int64_t>(kXmConvertDoubleDigits));
                absBound = xm::arith::XmI_RoundFactor(rnd) * ulp;
            }
            WriteErr(err, false, exact, absBound);
        }
        xm::arith::XmI_BigRealRoundedReset(&rounded);
    }
    xm::arith::XmI_BigRealFrameReset(&frame);
    return st;
}

/* ── 整数 / 有理数 / 定标数 → 实数 ───────────────────────────────────────── */

XmStatus XmBigReal_SetFromBigInt(XmBigReal v, const XmBigInt src, XmRnd rnd, XmErrBound* err)
{
#if XM_HAVE_MPFR
    return MpfrSetFromBigInt(v, src, rnd, err);
#endif
    /* `err` 是**必填**出参（03 篇 §8 范式 1 第 2 条 / §3.3）：不传即坏参数。 */
    if ((v == nullptr) || (src == nullptr) || (err == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (!ValidRnd(static_cast<int32_t>(rnd))) {
        return XM_BAD_PARAM;
    }
    const XmBigRealOpaque* handle = static_cast<XmBigRealOpaque*>(v);
    const int32_t prec = handle->rep.prec;
    const XmBigIntRep* srep = &static_cast<XmBigIntOpaque*>(src)->rep;

    XmI_BigRealFrame frame;
    xm::arith::XmI_BigRealFrameInit(&frame);
    const int32_t nbits = xm::arith::XmI_BigIntBitLength(srep);
    XmStatus st = XM_OK;
    bool sticky = false;
    if (nbits <= prec) {
        /* 整数能**精确**装进 p 位 ⇒ 直接进帧（左移补齐由舍入内核负责） */
        st = xm::arith::XmI_BigRealCopyMag(srep, kXmIBigRealFrameWords, &frame.mag);
        if (XM_SUCCEEDED(st)) {
            frame.lsbExp = 0; /* 整数的 LSB 指数 = 0 */
            frame.resSign = 0;
        }
    } else {
        /* 整数比 p 位长 ⇒ 只取最高 p+1 位 + 粘滞位（舍入判定仍归内核） */
        st = xm::arith::XmI_BigRealTopBits(srep, nbits, prec, &frame.mag, &sticky);
        if (XM_SUCCEEDED(st)) {
            frame.lsbExp = static_cast<int64_t>(nbits) - prec - 1;
            frame.resSign = sticky ? 1 : 0;
        }
    }
    bool exact = false;
    double absBound = 0.0;
    if (XM_SUCCEEDED(st)) {
        XmI_BigRealRounded rounded;
        xm::arith::XmI_BigRealRoundedInit(&rounded);
        st = xm::arith::XmI_BigRealRoundFrame(&frame, prec,
                                              DirFor(static_cast<int32_t>(rnd),
                                                     static_cast<int8_t>(srep->sign)),
                                              &rounded);
        if (XM_SUCCEEDED(st)) {
            exact = rounded.exact;
            if (!exact) {
                /* 误差界（本路径**单一项**）：被丢弃的低位在**保护位之下** ⇒ 真值落在
                 *   「帧值 + r」且 `r < ½·ulp`；而舍入判定**已把 r 计入**（粘滞位）
                 *   ⇒ 就近取整的误差 ≤ ½·ulp（恰在中点时取偶 ⇒ 误差**恰为** ½·ulp）。
                 *   定向模式的误差 ≤ 1·ulp。 */
                const double ulpP = xm::arith::XmI_Pow2Int(
                    rounded.exp2 - static_cast<int64_t>(prec));
                absBound = xm::arith::XmI_RoundFactor(rnd) * ulpP;
            }
            const int8_t outSign =
                (xm::arith::XmI_BigIntBitLength(&rounded.mag) == 0)
                    ? 0
                    : static_cast<int8_t>(srep->sign);
            st = StoreRounded(v, outSign, prec, static_cast<int8_t>(rnd), &rounded);
        }
        xm::arith::XmI_BigRealRoundedReset(&rounded);
    }
    xm::arith::XmI_BigRealFrameReset(&frame);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    WriteErr(err, handle->rep.degraded != 0, exact, absBound);
    return XM_OK;
}

XmStatus XmBigReal_SetFromRational(XmBigReal v, const XmRational src, XmRnd rnd,
                                    XmErrBound* err)
{
#if XM_HAVE_MPFR
    return MpfrSetFromRational(v, src, rnd, err);
#endif
    /* `err` 是**必填**出参（03 篇 §8 范式 1 第 2 条 / §3.3）：不传即坏参数。 */
    if ((v == nullptr) || (src == nullptr) || (err == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (!ValidRnd(static_cast<int32_t>(rnd))) {
        return XM_BAD_PARAM;
    }
    const XmBigRealOpaque* handle = static_cast<XmBigRealOpaque*>(v);
    const int32_t prec = handle->rep.prec;

    XmBigInt num = nullptr;
    XmBigInt den = nullptr;
    XmStatus st = XmRational_NumDen(src, &num, &den);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    const XmBigIntRep* nrep = &static_cast<XmBigIntOpaque*>(num)->rep;
    const XmBigIntRep* drep = &static_cast<XmBigIntOpaque*>(den)->rep;
    const int8_t numSign = static_cast<int8_t>(nrep->sign);

    /* ── 零分子（规范形 0/1）⇒ 值恒为 0（**精确**；不引入舍入）────────────
     *   ★ 必须在调用 `XmI_BigRealDivFrame` **之前**判零：该除帧的守卫是
     *   `if ((la == 0) || (lb == 0)) return XM_DOMAIN;`（`BigRealCore.hpp:493`）
     *   —— 它把**分子为零**也判成「值域外」（可它的注释写的是「除数为零」）。
     *   ⇒ 不在这里拦一道，零有理数（数学值应为 0）会被真真地返回 `XM_DOMAIN`。
     *   ★ 共享守卫**不动**：它被多条路径共用，改它会扩大 `retvallist --bidir`
     *   的可达集 ⇒ 污染另一道门禁的读数（故只改**调用点**）。
     *   判据用 `XmI_BigIntBitLength`（零 ⇒ 0），与共享守卫的 `la == 0` 同口径；
     *   分母恒 > 0（`XmRationalRep` 的不变量：分母为零在规约点就被 `XM_DOMAIN`
     *   拦下）⇒ 零分子时**不存在**「除数为零」的歧义。 */
    if (xm::arith::XmI_BigIntBitLength(nrep) == 0) {
        XmBigRealRep zero;
        zero.sign = 0;
        zero.prec = prec;
        zero.exp2 = 0;
        zero.limbs = nullptr;
        zero.rnd = static_cast<int8_t>(rnd);
        st = xm::arith::XmI_BigRealMakeRep(0, prec, 0, static_cast<int8_t>(rnd), nullptr, 0, &zero);
        if (!XM_SUCCEEDED(st)) {
            XmBigInt_Release(num);
            XmBigInt_Release(den);
            return st;
        }
        XmBigRealOpaque* target = static_cast<XmBigRealOpaque*>(v);
        if (target->rep.limbs != nullptr) {
            XmMem_Free(target->rep.limbs);
        }
        target->rep.sign = 0;
        target->rep.exp2 = 0;
        target->rep.limbs = zero.limbs;
        /* R8：结果句柄携带的模式**恒等于本次入参** `rnd`（零值路径也守 R7） */
        target->rep.rnd = zero.rnd;
        /* 零 ⇒ 精确（未发生任何舍入 ⇒ `err = {0,0}`；精度**退化**时按三档口径
         *   给 `{+inf,+inf}` —— 03 篇 §3.1 / §3.3）。 */
        WriteErr(err, handle->rep.degraded != 0, true, 0.0);
        XmBigInt_Release(num);
        XmBigInt_Release(den);
        return XM_OK;
    }

    XmI_BigRealFrame frame;
    xm::arith::XmI_BigRealFrameInit(&frame);
    XmBigIntRep ncopy = xm::arith::XmI_BigIntEmptyRep();
    XmBigIntRep dcopy = xm::arith::XmI_BigIntEmptyRep();
    st = xm::arith::XmI_BigRealCopyMag(nrep, kXmIBigRealFrameWords, &ncopy);
    if (XM_SUCCEEDED(st)) {
        st = xm::arith::XmI_BigRealCopyMag(drep, kXmIBigRealFrameWords, &dcopy);
    }
    if (XM_SUCCEEDED(st)) {
        st = xm::arith::XmI_BigRealDivFrame(&ncopy, 0, &dcopy, 0, prec, &frame);
    }
    xm::arith::XmI_BigIntReset(&ncopy);
    xm::arith::XmI_BigIntReset(&dcopy);
    if (!XM_SUCCEEDED(st)) {
        xm::arith::XmI_BigRealFrameReset(&frame);
        XmBigInt_Release(num);
        XmBigInt_Release(den);
        return st;
    }
    XmI_BigRealRounded rounded;
    xm::arith::XmI_BigRealRoundedInit(&rounded);
    st = xm::arith::XmI_BigRealRoundFrame(&frame, prec, DirFor(static_cast<int32_t>(rnd), numSign),
                                          &rounded);
    /* NOTE: 帧的 LSB 指数必须在 Reset 之前取出——它是「长除法的余数」这一
     *       **残差项**的上界（`2^帧LSB`）⇒ 误差界的**第一项**。 */
    const int64_t frameLsb = frame.lsbExp;
    xm::arith::XmI_BigRealFrameReset(&frame);
    bool exact = false;
    double absBound = 0.0;
    if (XM_SUCCEEDED(st)) {
        exact = rounded.exact;
        if (!exact) {
            /* 误差界（**两项**）：① 余数残差 `2^帧LSB`（长除法的不整除部分**真实
             *   存在**，且**不**被舍入判定完全吸收 ⇒ 不可省略）；② 末步舍入
             *   `k·ulp_p(结果)`。 */
            const double residual = xm::arith::XmI_Pow2Int(frameLsb);
            const double ulpP = xm::arith::XmI_Pow2Int(
                rounded.exp2 - static_cast<int64_t>(prec));
            absBound = residual + (xm::arith::XmI_RoundFactor(rnd) * ulpP);
        }
        const int8_t outSign =
            (xm::arith::XmI_BigIntBitLength(&rounded.mag) == 0) ? 0 : numSign;
        st = StoreRounded(v, outSign, prec, static_cast<int8_t>(rnd), &rounded);
    }
    xm::arith::XmI_BigRealRoundedReset(&rounded);
    XmBigInt_Release(num);
    XmBigInt_Release(den);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    WriteErr(err, handle->rep.degraded != 0, exact, absBound);
    return XM_OK;
}

XmStatus XmBigReal_SetFromFixed(XmBigReal v, const XmFixed src, XmRnd rnd, XmErrBound* err)
{
#if XM_HAVE_MPFR
    return MpfrSetFromFixed(v, src, rnd, err);
#endif
    /* `err` 是**必填**出参（03 篇 §8 范式 1 第 2 条 / §3.3）：不传即坏参数。 */
    if ((v == nullptr) || (src == nullptr) || (err == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (!ValidRnd(static_cast<int32_t>(rnd))) {
        return XM_BAD_PARAM;
    }
    const XmBigRealOpaque* handle = static_cast<XmBigRealOpaque*>(v);
    const int32_t prec = handle->rep.prec;

    int64_t units = 0;
    int32_t fracBits = 0;
    int32_t sign = 0;
    XmStatus st = XmFixed_Units(src, &units);
    if (XM_SUCCEEDED(st)) {
        st = XmFixed_FracBits(src, &fracBits);
    }
    if (XM_SUCCEEDED(st)) {
        st = XmFixed_Sign(src, &sign);
    }
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    if (units == 0) {
        XmBigRealRep zero;
        zero.sign = 0;
        zero.prec = prec;
        zero.exp2 = 0;
        zero.limbs = nullptr;
        zero.rnd = static_cast<int8_t>(rnd);
        st = xm::arith::XmI_BigRealMakeRep(0, prec, 0, static_cast<int8_t>(rnd), nullptr, 0, &zero);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        XmBigRealOpaque* target = static_cast<XmBigRealOpaque*>(v);
        if (target->rep.limbs != nullptr) {
            XmMem_Free(target->rep.limbs);
        }
        target->rep.sign = 0;
        target->rep.exp2 = 0;
        target->rep.limbs = zero.limbs;
        /* R8：结果句柄携带的模式**恒等于本次入参** `rnd`（零值路径也守 R7） */
        target->rep.rnd = zero.rnd;
        WriteErr(err, handle->rep.degraded != 0, true, 0.0); /* 零 ⇒ 精确 */
        return XM_OK;
    }

    const uint64_t mag = (units < 0) ? (~static_cast<uint64_t>(units) + 1ULL)
                                      : static_cast<uint64_t>(units);
    XmI_BigRealFrame frame;
    xm::arith::XmI_BigRealFrameInit(&frame);
    st = xm::arith::XmI_BigRealMakeMagU64(mag, 1, &frame.mag);
    bool exact = false;
    double absBound = 0.0;
    if (XM_SUCCEEDED(st)) {
        frame.lsbExp = -static_cast<int64_t>(fracBits);
        frame.resSign = 0;
        XmI_BigRealRounded rounded;
        xm::arith::XmI_BigRealRoundedInit(&rounded);
        st = xm::arith::XmI_BigRealRoundFrame(&frame, prec,
                                              DirFor(static_cast<int32_t>(rnd),
                                                     static_cast<int8_t>(sign)),
                                              &rounded);
        if (XM_SUCCEEDED(st)) {
            exact = rounded.exact;
            if (!exact) {
                /* 误差界（本路径**单一项**）：帧值**就是**真值（无对齐截断）⇒
                 *   误差只有末步舍入 ⇒ `k·ulp_p(结果)`。 */
                const double ulpP = xm::arith::XmI_Pow2Int(
                    rounded.exp2 - static_cast<int64_t>(prec));
                absBound = xm::arith::XmI_RoundFactor(rnd) * ulpP;
            }
            const int8_t outSign =
                (xm::arith::XmI_BigIntBitLength(&rounded.mag) == 0)
                    ? 0
                    : static_cast<int8_t>(sign);
            st = StoreRounded(v, outSign, prec, static_cast<int8_t>(rnd), &rounded);
        }
        xm::arith::XmI_BigRealRoundedReset(&rounded);
    }
    xm::arith::XmI_BigRealFrameReset(&frame);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    WriteErr(err, handle->rep.degraded != 0, exact, absBound);
    return XM_OK;
}

/* ── 实数 → 整数 / 有理数 / 定标数 ───────────────────────────────────────── */

XmStatus XmBigReal_ToBigInt(const XmBigReal v, XmRnd rnd, XmBigInt* out, XmErrBound* err)
{
#if XM_HAVE_MPFR
    return MpfrToBigInt(v, rnd, out, err);
#endif
    /* `err` 是**必填**出参（03 篇 §8 范式 1 第 2 条 / §3.3）：不传即坏参数。 */
    if ((v == nullptr) || (out == nullptr) || (err == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (!ValidRnd(static_cast<int32_t>(rnd))) {
        return XM_BAD_PARAM;
    }
    const XmBigRealRep* rep = &static_cast<XmBigRealOpaque*>(v)->rep;
    if (rep->sign == 0) {
        XmBigIntRep zero = xm::arith::XmI_BigIntEmptyRep();
        const XmStatus st = xm::arith::XmI_BigIntMakeHandle(&zero, out);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        WriteErr(err, rep->degraded != 0, true, 0.0); /* 零 ⇒ 精确 */
        return XM_OK;
    }
    const XmBigIntRep mant = MantView(rep);
    const int64_t lsbExp = rep->exp2 - rep->prec;

    XmBigIntRep intMag = xm::arith::XmI_BigIntEmptyRep();
    bool exact = false;
    XmStatus st = XM_OK;
    if (lsbExp > 0) {
        /* 值本身就是整数 ⇒ 无舍入；幅值 = 尾数左移 lsbExp */
        const int64_t total = static_cast<int64_t>(rep->prec) + lsbExp;
        if (total > xm::arith::kXmIBigIntMaxBits) {
            return XM_UNSUPPORTED; /* 表示能力边界 */
        }
        st = ShiftMagLeft(&mant, lsbExp, &intMag);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        exact = true;
    } else {
        st = RoundFrameToInt(&mant, lsbExp, static_cast<int32_t>(rnd), rep->sign, &intMag, &exact);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        if (xm::arith::XmI_BigIntBitLength(&intMag) > xm::arith::kXmIBigIntMaxBits) {
            xm::arith::XmI_BigIntReset(&intMag);
            return XM_UNSUPPORTED; /* 表示能力边界 */
        }
    }
    const int32_t bits = xm::arith::XmI_BigIntBitLength(&intMag);
    /* NOTE: BigInt 的不变量是「nlimbs = 最小字数」⇒ 进内核前必须规约
     *       （幅值由帧的 4 字缓冲承载，尾部的空字会让 ToI64 误判溢出）。 */
    xm::arith::XmI_BigIntNormalize(&intMag);
    intMag.sign = (bits == 0) ? 0 : rep->sign;
    const XmStatus pub = xm::arith::XmI_BigIntMakeHandle(&intMag, out);
    if (!XM_SUCCEEDED(pub)) {
        xm::arith::XmI_BigIntReset(&intMag);
        return pub;
    }
    /* 误差界（第二档）：发生取整 ⇒ `abs = 1`（**整数网格的 ulp = 1**；就近取整的
     *   实际上界是 ½，定向模式是 1 ⇒ 取 1 是安全值）、`rel = 0`。 */
    WriteErr(err, rep->degraded != 0, exact, 1.0);
    return XM_OK;
}

XmStatus XmBigReal_ToRational(const XmBigReal v, XmRnd rnd, XmRational* out, XmErrBound* err)
{
#if XM_HAVE_MPFR
    return MpfrToRational(v, rnd, out, err);
#endif
    /* `err` 是**必填**出参（03 篇 §8 范式 1 第 2 条 / §3.3）：不传即坏参数。 */
    if ((v == nullptr) || (out == nullptr) || (err == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (!ValidRnd(static_cast<int32_t>(rnd))) {
        return XM_BAD_PARAM;
    }
    const XmBigRealRep* rep = &static_cast<XmBigRealOpaque*>(v)->rep;
    if (rep->sign == 0) {
        XmRational zero = nullptr;
        const XmStatus st = XmRational_FromInts(0, 1, &zero);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        *out = zero;
        WriteErr(err, rep->degraded != 0, true, 0.0); /* 零 ⇒ 精确 */
        return XM_OK;
    }
    /* 值 = M × 2^(exp2 - prec) ⇒ 有理数（分母恒为 2 的幂 ⇒ 必可约分） */
    const int64_t d = static_cast<int64_t>(rep->prec) - rep->exp2; /* 正 ⇒ 分母是 2 的幂 */
    if (d > static_cast<int64_t>(xm::arith::kXmIRationalMaxBits)) {
        return XM_UNSUPPORTED; /* 分母的位数超出有理数的幅值边界 */
    }
    if ((d < 0) && ((-d) > static_cast<int64_t>(xm::arith::kXmIRationalMaxBits))) {
        return XM_UNSUPPORTED; /* 分子的位数超出有理数的幅值边界 */
    }
    /* 分子 = M 的奇数部分（M = 2^twos × 奇数） */
    const uint64_t m0 = rep->limbs[0];
    int32_t twos = 0;
    if (m0 != 0ULL) {
        uint64_t t = m0;
        while ((t & 1ULL) == 0ULL) {
            t >>= 1;
            ++twos;
        }
    }
    XmBigIntRep numRep = xm::arith::XmI_BigIntEmptyRep();
    XmBigIntRep denRep = xm::arith::XmI_BigIntEmptyRep();
    XmStatus st = xm::arith::XmI_BigRealMakeMagU64((m0 == 0ULL) ? 0ULL : (m0 >> twos), 1,
                                                   &numRep);
    if (XM_SUCCEEDED(st)) {
        /* 分子再乘 2^max(0, exp2 - prec + twos) */
        const int64_t extra = rep->exp2 - static_cast<int64_t>(rep->prec) + twos;
        if (extra > 0) {
            XmBigIntRep shifted = xm::arith::XmI_BigIntEmptyRep();
            st = xm::arith::XmI_BigRealCopyMag(&numRep, kXmIBigRealFrameWords, &shifted);
            if (XM_SUCCEEDED(st)) {
                xm::arith::XmI_BigRealShiftLeft(&shifted, static_cast<int32_t>(extra));
                xm::arith::XmI_BigIntMove(&numRep, &shifted);
            }
        }
    }
    if (XM_SUCCEEDED(st)) {
        /* 分母 = 2^max(0, prec - exp2 - twos) */
        const int64_t denExp = (d > 0) ? (d - twos) : 0;
        st = xm::arith::XmI_BigRealMakeMagU64(1ULL, 1, &denRep);
        if (XM_SUCCEEDED(st) && (denExp > 0)) {
            xm::arith::XmI_BigRealShiftLeft(&denRep, static_cast<int32_t>(denExp));
        }
    }
    if (!XM_SUCCEEDED(st)) {
        xm::arith::XmI_BigIntReset(&numRep);
        xm::arith::XmI_BigIntReset(&denRep);
        return st;
    }
    /* 能力边界：约分后的分子/分母各 ≤ 64 位 */
    if ((xm::arith::XmI_BigIntBitLength(&numRep) > xm::arith::kXmIRationalMaxBits) ||
        (xm::arith::XmI_BigIntBitLength(&denRep) > xm::arith::kXmIRationalMaxBits)) {
        xm::arith::XmI_BigIntReset(&numRep);
        xm::arith::XmI_BigIntReset(&denRep);
        return XM_UNSUPPORTED;
    }
    numRep.sign = rep->sign;
    /* NOTE: 进 BigInt 内核前规约字数（BigInt 的不变量：nlimbs = 最小字数）。 */
    xm::arith::XmI_BigIntNormalize(&numRep);
    xm::arith::XmI_BigIntNormalize(&denRep);
    XmBigInt num = nullptr;
    XmBigInt den = nullptr;
    st = xm::arith::XmI_BigIntMakeHandle(&numRep, &num);
    if (XM_SUCCEEDED(st)) {
        st = xm::arith::XmI_BigIntMakeHandle(&denRep, &den);
    }
    if (!XM_SUCCEEDED(st)) {
        XmBigInt_Release(num);
        XmBigInt_Release(den);
        xm::arith::XmI_BigIntReset(&numRep);
        xm::arith::XmI_BigIntReset(&denRep);
        return st;
    }
    st = XmRational_FromBigInts(num, den, out);
    XmBigInt_Release(num);
    XmBigInt_Release(den);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    WriteErr(err, rep->degraded != 0, true, 0.0); /* 恒精确（二进有理数 → 有理数） */
    return XM_OK;
}

XmStatus XmBigReal_ToFixed(const XmBigReal v, int32_t frac_bits, XmRnd rnd, XmFixed* out,
                            XmErrBound* err)
{
#if XM_HAVE_MPFR
    return MpfrToFixed(v, frac_bits, rnd, out, err);
#endif
    /* `err` 是**必填**出参（03 篇 §8 范式 1 第 2 条 / §3.3）：不传即坏参数。 */
    if ((v == nullptr) || (out == nullptr) || (err == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (!ValidRnd(static_cast<int32_t>(rnd))) {
        return XM_BAD_PARAM;
    }
    if ((frac_bits < 0) || (frac_bits > xm::arith::kXmIFixedMaxFracBits)) {
        return XM_UNSUPPORTED; /* 定标数的小数位边界（能力边界） */
    }
    const XmBigRealRep* rep = &static_cast<XmBigRealOpaque*>(v)->rep;
    if (rep->sign == 0) {
        XmFixed zero = nullptr;
        const XmStatus st = XmFixed_New(frac_bits, &zero);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        *out = zero;
        WriteErr(err, rep->degraded != 0, true, 0.0); /* 零 ⇒ 精确 */
        return XM_OK;
    }
    const XmBigIntRep mant = MantView(rep);
    /* 目标单位数 = round(值 × 2^frac_bits) ⇒ 帧的 LSB 指数平移 frac_bits */
    const int64_t lsbExp =
        (rep->exp2 - static_cast<int64_t>(rep->prec)) + static_cast<int64_t>(frac_bits);
    XmBigIntRep intMag = xm::arith::XmI_BigIntEmptyRep();
    bool exact = false;
    XmStatus st = XM_OK;
    if (lsbExp > 0) {
        const int64_t total = static_cast<int64_t>(rep->prec) + lsbExp;
        if (total > 63) {
            return XM_NUMERIC; /* 幅值装不下（溢出可检测，不饱和） */
        }
        st = ShiftMagLeft(&mant, lsbExp, &intMag);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        exact = true;
    } else {
        st = RoundFrameToInt(&mant, lsbExp, static_cast<int32_t>(rnd), rep->sign, &intMag, &exact);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        if (xm::arith::XmI_BigIntBitLength(&intMag) > 63) {
            xm::arith::XmI_BigIntReset(&intMag);
            return XM_NUMERIC;
        }
    }
    const uint64_t mag =
        (xm::arith::XmI_BigIntBitLength(&intMag) == 0) ? 0ULL : intMag.limbs[0];
    xm::arith::XmI_BigIntReset(&intMag);
    /* 值 = 符号 × 幅值 × 2^-frac_bits ⇒ 单位数带符号 */
    const int64_t units =
        (rep->sign < 0) ? -static_cast<int64_t>(mag) : static_cast<int64_t>(mag);
    XmFixed fixed = nullptr;
    st = XmFixed_FromUnits(units, frac_bits, &fixed);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    *out = fixed;
    /* 误差界（第二档）：发生舍入 ⇒ `abs = 2^-frac_bits`（**定点网格的 ulp**；
     *   就近取整的实际上界是 ½，取 1 是安全值）、`rel = 0`。 */
    WriteErr(err, rep->degraded != 0, exact,
             xm::arith::XmI_Pow2Int(-static_cast<int64_t>(frac_bits)));
    return XM_OK;
}
