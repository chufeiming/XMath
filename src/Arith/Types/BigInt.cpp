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
 *      调用方只能猜。⚠ **rev2**：幅值上界由 64 位上移到 **65536 位**
 *      （`kXmIBigIntPublicMaxLimbs` = 1024 字）；两档的**划分不变**，只是边界
 *      本身变宽了——边界是可预知的常量，不是运行期的意外。
 *
 *      **R4 幂运算先做位数上界估计**：否则 `2^(2^32)` 这类请求会把库拖进近乎
 *      无限的长算。先按 `|base| >= 2` 的位数下界判定（结果位数的下界），
 *      注定溢出即立刻返回 XM_NUMERIC（不浪费调用方的等待）；估计只给**下界**，
 *      真正的越界判定在结果返回前再做一次（上下界夹逼才不漏判）。
 *
 *      **R5 精确值 → double 的转换底座走「整数位运算」而非「十进制文本」**：
 *      `XmBigInt_ToDouble` 要给的是**正确舍入**（round-to-nearest-even）的
 *      double ⇒ 必须直接读尾数的二进制位（取最高 53 位 + sticky 位 + 中点取偶）。
 *      ⚠ **两条被否掉的路径**（理由写在这里，免得日后有人"顺手简化"回去）：
 *      ① `std::strtod(XmBigInt_ToStr(...))` —— 十进制有无限长尾数 ⇒
 *      「十进制 → 二进制」与「二进制 → 十进制」两次舍入**可能差 1 ulp** ⇒
 *      **不保证**等于该整数的正确舍入；② 先转 `long double` 再降精度 ——
 *      x86-64 的 `long double` 是 80 位扩展精度、AArch64 上是 128 位 ⇒
 *      同一份代码在不同平台给出不同结果 ⇒ **违反 03 篇 §6 的位级可复现**；
 *      且扩展精度的中间值在某些平台上会被优化掉 ⇒ 结果不可预期。
 *      故本文件只用 `uint64_t` 位运算 + `std::bit_cast` 组装位模式 ⇒
 *      **零分配、零浮点中间量、跨平台逐位一致**。
 *------------------------------------------------------------------------------
 *  依赖:   arith/bigint、core/mem、core/status、arith/internal/types、
 *          arith/internal/checkedint、arith/internal/arithnum
 *  导出:   XmBigInt_Release、XmBigInt_Copy、XmBigInt_FromI64、XmBigInt_FromU64、
 *          XmBigInt_FromStr、XmBigInt_Sign、XmBigInt_IsZero、XmBigInt_BitLength、
 *          XmBigInt_ToI64、XmBigInt_ToU64、XmBigInt_ToDouble、XmBigInt_Add、
 *          XmBigInt_Sub、XmBigInt_Mul、XmBigInt_Div、XmBigInt_Mod、XmBigInt_Neg、
 *          XmBigInt_Abs、XmBigInt_Pow、XmBigInt_Cmp、XmBigInt_ToStr、
 *          XmBigInt_MaxBits、XmArith_AddI64、XmArith_SubI64、XmArith_MulI64、
 *          XmArith_DivI64
 *  不变量: 产出的 Rep 恒满足 sign==0 ⇒ nlimbs==0、nlimbs>0 ⇒ 最高字非零；
 *          失败路径不改写任何出参；XM_OVERFLOW 路径写入需求长度
 *  线程:   confined（无全局可变状态；句柄由调用方独占）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-20  rev1  初版（W2-O201：L0-Arith 任意精度整数公共 API）
 *      2026-10-22  rev2  多字内核（台账 A-049）：幅值上界 64 位 → 65536 位；
 *                    解析/格式化下沉到内核的分块文本化底座
 *      2026-10-23  rev3  新增 `XmBigInt_ToDouble`：**正确舍入**（round-to-nearest-even）
 *                    的整数 → double 转换底座（最高 53 位 + sticky 位 + 中点取偶）；
 *                    **零分配**（只读尾数 ⇒ 无 XM_OOM 路径）
 *      2026-10-24  rev4  M1/M2/M3 整改：`XmBigInt_ToDouble` **加 `XmErrBound`
 *                    出参**（03 篇 §8 范式 1：近似值入口必须带；**必填**，NULL ⇒
 *                    `XM_BAD_PARAM`）并给出**三档**误差界（精确 `{0,0}` / 有限
 *                    绝对界 `{½·ulp, 2^-53}` / 退化未知 `{+inf,+inf}`）
 *============================================================================*/

#include "XMath/Arith/BigInt.h"

#include <stddef.h>
#include <stdint.h>
#include <bit>
#include <cstring>

#include "XMath/Core/Mem.h"
#include "XMath/Core/Status.h"

#include "Arith/Internal/ArithNum.hpp"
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

/// 幅值的**尾随零比特数**（零 ⇒ 0）
/// @note 只读尾数 ⇒ 零分配（转换底座不得分配任何内存）。
int32_t TrailingZeroBits(const XmBigIntRep* rep)
{
    if ((rep == nullptr) || (rep->nlimbs == 0)) {
        return 0;
    }
    int32_t tz = 0;
    for (int32_t i = 0; i < rep->nlimbs; ++i) {
        const uint64_t word = rep->limbs[i];
        if (word == 0ULL) {
            tz += 64;
            continue;
        }
        tz += static_cast<int32_t>(std::countr_zero(word));
        break;
    }
    return tz;
}

/// 幅值的**有效位长**（剥掉尾随零比特后的位长；零 ⇒ 0）
/// @note 「有效位」= 去掉二进制尾随零后的有效数字位（significand）。f64 有 53 位
///       有效尾数 ⇒ 一个整数能在 f64 中**精确表示** ⟺ 有效位长 ≤ 53（V2-003）。
int32_t EffectiveBitLength(const XmBigIntRep* rep)
{
    if ((rep == nullptr) || (rep->nlimbs == 0)) {
        return 0;
    }
    return xm::arith::XmI_BigIntBitLength(rep) - TrailingZeroBits(rep);
}

/// 取幅值的**奇数部分**（剥掉 `tz` 个尾随零比特后的值）
/// @param[in]  rep    幅值
/// @param[in]  tz     尾随零比特数
/// @param[in]  effBits 有效位长（调用方保证 ≤ 53 ⇒ 结果装得进单个 64 位字）
/// @return 奇数部分（幅值 = 该值 × 2^tz）
uint64_t OddPart(const XmBigIntRep* rep, int32_t tz, int32_t effBits)
{
    uint64_t m = 0ULL;
    for (int32_t b = 0; b < effBits; ++b) {
        const int32_t idx = tz + b;
        const uint64_t word = rep->limbs[idx / 64];
        /* ⚠ **按位下标直接置位**（不是 `m = (m << 1) | bit`）：后者会把**先提取的
         *   位放到最高位** ⇒ 得到的是**位序颠倒**的数（对 1、3、5 这类**回文**的
         *   奇数部分恰好看不出来 ⇒ 必须用非回文样例（10^9 的奇数部分 1953125）才
         *   能暴露）。`b ≤ 52` ⇒ 移位不越界、结果装得进 53 位。 */
        m |= ((word >> (idx % 64)) & 1ULL) << b;
    }
    return m;
}

/// 字符转数字值（返回 -1 表示非法）
/// @note 数字字符的判定与进制解析已下沉到 `XmI_BigIntParseMagnitude`
///       （`src/Arith/Backend/BigIntDecimal.cpp`）⇒ 本文件不再私持一份。

/// 取幅值的第 idx 位（0 = 最低位）；调用方保证 idx 落在 [0, 位长) 内
/// @note 只读尾数 ⇒ 零分配（转换底座不得分配任何内存）。
bool BitAt(const XmBigIntRep* rep, int32_t idx)
{
    const uint64_t word = rep->limbs[idx / 64];
    return ((word >> (idx % 64)) & 1ULL) != 0ULL;
}

/// 幅值的低位区间 [0, count-1] 内是否有任一位非零（count ≤ 0 ⇒ false）
/// @note 区间上界按**字**取整后再用掩码裁掉多余的高位 ⇒ 不会读到区间外的位。
bool AnyLowBit(const XmBigIntRep* rep, int32_t count)
{
    if (count <= 0) {
        return false;
    }
    const int32_t words = (count + 63) / 64;
    for (int32_t i = 0; i < words; ++i) {
        uint64_t word = rep->limbs[i];
        if (i == (words - 1)) {
            const int32_t rest = count % 64;
            if (rest != 0) {
                word &= (1ULL << rest) - 1ULL; /* 只看区间内的位 */
            }
        }
        if (word != 0ULL) {
            return true;
        }
    }
    return false;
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
    /* 空串判**坏参数**（2026-10-24 rev4，V2-001 裁定）：空串**既不是**非法数字
     *   字符、**也不是**「只有符号没有数字」⇒ 按 03 篇 §5.1 的区分意图，
     *   `XM_BAD_PARAM` =「我的参数脏了」、`XM_DOMAIN` =「数学上不存在」
     *   ⇒ 空串属**前者**。调用方若按 `XM_DOMAIN` 分支处理空串，会把**数据问题**
     *   误判成**数学问题**。公共头的 `@retval` 清单本就含 `XM_BAD_PARAM`
     *   ⇒ **公共面零变更、零 ABI 漂移**。 */
    if ((s == nullptr) || (s[0] == '\0') || (out == nullptr)) {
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
    /* 解析下沉到内核的多字解析器（分块推进 ⇒ 代价与「块数 × 字数」成正比） */
    XmBigIntRep tmp = xm::arith::XmI_BigIntEmptyRep();
    const XmStatus st = xm::arith::XmI_BigIntParseMagnitude(
        s + i, static_cast<int32_t>(std::strlen(s + i)), base, &tmp);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    xm::arith::XmI_BigIntSetSign(&tmp, sign); /* 零的符号恒为 0（无 -0） */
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

/* ── 转换：正确舍入到 double（round-to-nearest-even）────────────────────── */

XmStatus XmBigInt_ToDouble(const XmBigInt v, double* out, XmErrBound* err)
{
    /* `err` 是**必填**出参（03 篇 §8 范式 1 第 2 条 / §3.3）：不传即坏参数。 */
    if ((v == nullptr) || (out == nullptr) || (err == nullptr)) {
        return XM_BAD_PARAM;
    }
    const XmBigIntRep& rep = v->rep;
    if (rep.nlimbs == 0) {
        *out = 0.0; /* 零 ⇒ +0.0（**正零**；本层的零没有 -0 形态） */
        xm::arith::XmI_WriteErrBound(err, false, true, 0.0); /* 零 ⇒ 精确 */
        return XM_OK;
    }
    const int32_t bits = xm::arith::XmI_BigIntBitLength(&rep);
    if (bits > 1024) {
        return XM_DOMAIN; /* 幅值超出 double 可表示范围（值域外，03 篇 §5.1） */
    }
    /* 「精确」的**充要判据**（2026-10-24 rev4，V2-003 裁定）：**有效位长** ≤ 53
     *   （有效位 = 剥掉二进制尾随零后的有效数字位）⇒ 值**精确可表示**。
     *   ⚠ **位长 `L` 不是判据**：`L ≤ 53` 会漏掉一整类精确值（`2^53`、`2^54`、
     *   `3·2^52`、`5·2^52` … 它们的尾随零多、有效位 ≤ 53 ⇒ 全是精确值）；
     *   而 `|v| ≤ 2^53` 则**不充分**（`3·2^52 = 13510798882111488` 精确可表示
     *   却大于 2^53）**也不必要**（`2^54` 精确可表示）。f64 有 53 位有效尾数 ⇒
     *   「整数能在 f64 中精确表示」⟺「有效位长 ≤ 53」⇒ 充要。
     *   零值在上面已特判（精确 ⇒ `{0,0}`）。 */
    const int32_t effBits = EffectiveBitLength(&rep);
    if (effBits <= 53) {
        /* 值 = 奇数部分 × 2^tz ⇒ 两段都精确 ⇒ 乘积也精确（幅值 ≤ DBL_MAX：
         *   `L ≤ 1024` 且有效位 ≤ 53 ⇒ 值 ≤ (2^53−1)·2^971 = DBL_MAX）。 */
        const int32_t tz = bits - effBits;
        const uint64_t odd = OddPart(&rep, tz, effBits);
        const double mag = static_cast<double>(odd) * xm::arith::XmI_Pow2Int(tz);
        *out = (rep.sign < 0) ? -mag : mag;
        xm::arith::XmI_WriteErrBound(err, false, true, 0.0); /* 精确可表示 ⇒ 精确 */
        return XM_OK;
    }
    /* 取**最高 53 位**作尾数，被丢弃的低 shift 位折成一个 sticky 位 */
    int32_t shift = bits - 53;
    uint64_t mant = 0ULL;
    for (int32_t k = 52; k >= 0; --k) {
        const int32_t idx = shift + k;
        const uint64_t word = rep.limbs[idx / 64];
        mant = (mant << 1) | ((word >> (idx % 64)) & 1ULL);
    }
    /* 就近舍入到偶：半 ulp 位 = 被丢弃部分的最高位（bit shift-1）；
       其下任一位非零 ⇒ **超过**半 ulp ⇒ 进位；恰在半 ulp ⇒ **中点取偶** */
    const bool halfBit = BitAt(&rep, shift - 1);
    const bool belowHalf = AnyLowBit(&rep, shift - 1);
    bool roundUp = false;
    if (halfBit) {
        roundUp = belowHalf || ((mant & 1ULL) != 0ULL);
    }
    if (roundUp) {
        ++mant;
        if (mant == (1ULL << 53)) {
            mant >>= 1; /* 尾数进位 ⇒ 规格化右移一位（指数 +1） */
            ++shift;
        }
    }
    const int32_t expo = shift + 52; /* 无偏指数 E：值 = 1.f × 2^E */
    if (expo > 1023) {
        return XM_DOMAIN; /* 舍入后仍超出 DBL_MAX（值域外） */
    }
    const uint64_t biased = static_cast<uint64_t>(expo + 1023);
    uint64_t outBits = (biased << 52) | (mant - (1ULL << 52));
    if (rep.sign < 0) {
        outBits |= 0x8000000000000000ULL;
    }
    *out = std::bit_cast<double>(outBits);
    /* 发生了舍入 ⇒ 误差界：正确舍入的绝对上界 = ½·ulp(结果)，相对上界 = 2^-53。
     * ⚠ `abs` **不取 0**：按 03 篇 §3.1「`abs` 是 |真值 − 近似| ≤ abs 的上界」，
     *   取 0 等于宣称「误差为 0」⇒ 与「发生了舍入」矛盾 ⇒ 那是假陈述。 */
    err->abs = xm::arith::XmI_Pow2Int(static_cast<int64_t>(expo) - 53); /* ½·ulp */
    err->rel = xm::arith::XmI_Pow2Int(-53);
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
    if (!xm::arith::XmI_BigIntFitsPublic(&tmp)) {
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
    if (!xm::arith::XmI_BigIntFitsPublic(&tmp)) {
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
    if (!xm::arith::XmI_BigIntFitsPublic(&tmp)) {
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
    if (!xm::arith::XmI_BigIntFitsPublic(&quot)) {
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
    if (!xm::arith::XmI_BigIntFitsPublic(&rem)) {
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
    if (!xm::arith::XmI_BigIntFitsPublic(&result)) {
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
    int32_t ndigits = 0;
    XmStatus st = xm::arith::XmI_BigIntToDecimal(&rep, nullptr, 0, &ndigits);
    if (!XM_SUCCEEDED(st)) {
        return st;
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
    int32_t got = 0;
    st = xm::arith::XmI_BigIntToDecimal(&rep, digits, ndigits, &got);
    if (!XM_SUCCEEDED(st) || (got != ndigits)) {
        XmMem_Free(digits);
        return XM_SUCCEEDED(st) ? XM_OOM : st;
    }
    size_t pos = 0u;
    if (signLen == 1u) {
        buf[0] = '-';
        pos = 1u;
    }
    /* 内核给出的十进制数字已是**高位在前** */
    for (int32_t i = 0; i < got; ++i) {
        buf[pos + static_cast<size_t>(i)] = digits[i];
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
