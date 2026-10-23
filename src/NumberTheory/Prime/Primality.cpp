/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Primality.cpp
 *  模块:   numtheory（L1 数论·多项式·有限域） / prime（素性判定）
 *  职责:   素性判定公共入口 `XmNumberTheory_IsPrime`（确定性路径 + 概率路径）
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 阈值比较用「十进制串」而不是「硬编码常量」**：确定性阈值
 *      `3317044064679887385961981`（≈3.317×10²⁴）**装不进 64 位**，而本层的
 *      输入类型 `XmBigInt` 的幅值上限是 **65536 位**（`XmBigInt_MaxBits`）⇒ 用
 *      数值常量比较根本写不出来。用**十进制串的字典序比较**（先比长度、再比字符）
 *      则与位宽无关，且在 L0-Arith 将来接入多精度后端时**自动继续有效**（不需要
 *      改代码）。⚠ **2026-10-23 订正**：原文写「`XmBigInt` 在内置回退构型下也
 *      只有 64 位」⇒ 与实现不符（65536 位）⇒ 本轮按实现订正。
 *
 *      **R2 阈值内是「证明」，阈值上是「概率」，两者不可混标**：阈值内用 12
 *      底数集的强 Miller–Rabin —— 该底数集在阈值内给出**证明性**判定 ⇒
 *      `cert = XM_CERT_EXACT`；阈值外走 BPSW（强 MR 底数 2 + Lucas 判据）⇒
 *      判为合数时 `cert = XM_CERT_EXACT`（见证底数/见证序列即证书），判为
 *      probable prime 时 `cert = XM_CERT_UNVERIFIED`（概率方法**无误差上界**
 *      可给，03 篇 §3.1 禁止用 0 冒充精确）。
 *
 *      **R3 本入口不返回 `XM_CERT_INCONCLUSIVE`**：在能力边界内判定**总是有
 *      结论**（要么证明为素、要么证明为合数、要么明确降级为 UNVERIFIED）⇒
 *      "不知道"没有对应的合法状态；调用方不得把 INCONCLUSIVE 当结论用。
 *
 *      **R4 输入边界写死**：n < 2（0、1、负数）⇒ `XM_BAD_PARAM` 且**不写任何
 *      出参** ⇒ 调用方可据此断言出参仍是自己的哨兵值（22 篇 §3.1）。
 *
 *      **R5 确定性**：路径选择只依赖 n 的数值（不含随机、不含时间）⇒ 同一输入
 *      两次调用给出**逐位相同**的结论与证书（03 篇 §6）。
 *------------------------------------------------------------------------------
 *  依赖:   numtheory/internal/types、numtheory/prime（公共头）、arith/bigint、
 *          core/status、core/precision
 *  导出:   XmNumberTheory_IsPrime
 *  不变量: 成功路径下 is_prime ∈ {0,1} 且 cert ∈ {XM_CERT_EXACT, XM_CERT_UNVERIFIED}；
 *          失败路径不改写任何出参
 *  线程:   confined（无全局可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（L1 数论第一批切片：素性判定）
 *============================================================================*/
#include "NumberTheory/Internal/Types.hpp"

#include "XMath/Arith/BigInt.h"
#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"
#include "XMath/NumberTheory/Prime.h"

#include <cstddef>

namespace {

/// 确定性 Miller–Rabin（12 底数集）的证明性阈值（十进制串）
/// @note 该常量的**确切出处与年份未直接验证**（05 篇 §4.1 纪律 1 已作同样登记）。
constexpr char kXmMrThreshold[] = "3317044064679887385961981";

/// 十进制串比较（无前导零、无符号）：先比长度，再比字典序
int32_t CompareDecimal(const char* a, size_t alen, const char* b, size_t blen)
{
    if (alen != blen) {
        return (alen < blen) ? -1 : 1;
    }
    for (size_t i = 0; i < alen; ++i) {
        if (a[i] != b[i]) {
            return (a[i] < b[i]) ? -1 : 1;
        }
    }
    return 0;
}

/// 取整数的十进制串（不带符号；缓冲末位补 '\0'；失败不写 out）
/// @note 十进制串的**长度由输入幅值决定**（输入幅值上限 65536 位 ⇒ 十进制最多
///       约 19729 位）⇒ 申请量**随输入增长** ⇒ 走层内缓冲（Core 分配原语）⇒
///       失败返回 XM_OOM。
XmStatus BigToDecimal(const XmBigInt v, xm::numtheory::XmI_Buffer<char>* out)
{
    size_t len = 0u;
    XmStatus st = XmBigInt_ToStr(v, nullptr, 0u, &len);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    st = out->Resize(len + 1u);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    st = XmBigInt_ToStr(v, out->Data(), len, &len);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    out->Data()[len] = '\0';
    out->Truncate(len);
    return XM_OK;
}

} /* namespace */

XmStatus XmNumberTheory_IsPrime(const XmBigInt n, int32_t* is_prime, XmCert* cert)
{
    if ((n == nullptr) || (is_prime == nullptr) || (cert == nullptr)) {
        return XM_BAD_PARAM;
    }
    int32_t sign = 0;
    XmStatus st = XmBigInt_Sign(n, &sign);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    if (sign < 0) {
        return XM_BAD_PARAM; /* 负数不是素性判定的合法输入（05 篇 §6 锚点 3） */
    }
    if (sign == 0) {
        return XM_BAD_PARAM; /* 0 既非素也非合数 */
    }
    xm::numtheory::XmI_Buffer<char> dec;
    st = BigToDecimal(n, &dec);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    if ((dec.Size() == 1u) && (dec[0] == '1')) {
        return XM_BAD_PARAM;
    }
    xm::numtheory::XmIBigInt value;
    st = xm::numtheory::XmI_BigFromDecimal(dec.Data(), &value);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    const bool deterministic =
        (CompareDecimal(dec.Data(), dec.Size(), kXmMrThreshold, sizeof(kXmMrThreshold) - 1u) < 0);
    int32_t verdict = 0;
    if (deterministic) {
        st = xm::numtheory::XmI_IsPrimeDeterministic(value, &verdict);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        *is_prime = verdict;
        *cert = XM_CERT_EXACT;
    } else {
        st = xm::numtheory::XmI_IsPrimeProbable(value, &verdict);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        *is_prime = verdict;
        /* 概率路径：判为合数是有见证的确定性结论；判为 probable prime 则
         * **没有**可给出的误差上界 ⇒ 只能标 UNVERIFIED（03 篇 §3.1）。 */
        *cert = (verdict != 0) ? XM_CERT_UNVERIFIED : XM_CERT_EXACT;
    }
    return XM_OK;
}
