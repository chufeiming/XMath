/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Factor.cpp
 *  模块:   numtheory（L1 数论·多项式·有限域） / poly/factor（不可约因式分解）
 *  职责:   `Q[x]` 上的完整不可约因式分解（Berlekamp + Cantor–Zassenhaus）
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 三步式（05 篇 §4.2 纪律 8）**：平方自由分解 → Berlekamp →
 *      Cantor–Zassenhaus。本文件是**第二步与第三步**；第一步**复用**已落地的
 *      `XmNumberTheory_PolySquareFree`（不另写一份 Yun）⇒ 平方自由分解的语义
 *      （各部分两两互素、各自平方自由、`∏ parts[i]^(i+1)` 精确复原原式）由那条
 *      已落地的公共入口统一保证。
 *
 *      **R2 模 `p` 上分解、回到 `Q[x]` 用「有理重构」而非 Hensel 提升**：设 `g`
 *      是**首一**有理系数多项式，清分母后取本原部分得 `A ∈ Z[x]`（本原、首项
 *      系数为正）。取素数 `p`（`p ∤ A` 的首项系数 ⇒ 次数不丢）且 `A mod p`
 *      **平方自由**，把 `A mod p` **首一化**后在 `F_p[x]` 上分解成首一不可约
 *      因子 `g_1 … g_k`。每个 `g_i` 对应一组真因子之积 `H_i`（`H_i ≡ g_i (mod p)`，
 *      逐系数）。由 **Mignotte 界**知 `H_i` 的系数绝对值 ≤ `A_bound`、分母 ≤
 *      `B_bound`；当 `p > 2·A_bound·B_bound` 时，**满足同余的有理数在给定界内
 *      唯一** ⇒ 用扩展欧几里得做**有理重构**即可**精确**取回 `H_i` ⇒ 递归分解
 *      `H_i` 即可。⇒ 全程**精确整数运算**，无任何浮点、无随机源。
 *
 *      **R2′ 碎片分组是**必要**环节（不是可选优化）**：模 `p` 的不可约因子与
 *      `Q[x]` 的不可约因子**不是**一一对应——某个有理因子在模 `p` 下可能**分裂**
 *      成多片（例：`x^4+1 = Φ8` 的伽罗瓦群是 2-群 ⇒ `ord_8(p) ≤ 2` ⇒ 在**每个奇素数**
 *      下都分裂 ⇒ 「换素数重试」对它**无效**；⚠ **分裂形态随 `p mod 8` 而变**：
 *      `p ≡ 1 (mod 8)` ⇒ 裂成 **4 个一次因子**；`p ≡ 3, 5, 7 (mod 8)` ⇒ 裂成
 *      **2 个不可约二次因子**（本实现对 `x^4+1` 取 `p = 97` ⇒ 落在**前者**））。
 *      ⚠ **订正（2026-10-24，V-6b 复核 D3）**：本条曾写作「在**任何**素数下都分裂成
 *      两个二次因子」⇒ ⇒ **形态说错**（`p ≡ 1 (mod 8)` 时裂成 **4 个一次因子**）⇒ ⇒
 *      **结论不变**（`ord_8(p) ≤ 2` ⇒ 必分裂 ⇒ 「换素数重试」无效）。
 *      此时**单片**有理重构取回的是
 *      **伪因子**（有理重构只保证「与该片同余的那个有理数」**唯一**，**不**保证它
 *      是有理因子）⇒ 必须把碎片**分组**：判据是「每组重构的结果必须**整除**原式，
 *      且各组之积必须**精确**等于原式」⇒ 分组搜索按**组大小升序**枚举 ⇒ 命中的是
 *      **最细**的合法划分（只有「全部碎片同属一组」才成立时 ⇒ 原式不可约）。
 *
 *      **R3 一切「随机」都被换成确定性序列（03 篇 §6 位级可复现）**：
 *      ① 模 `p` 的选择：从 `lower` 往上逐个取**素数**（试除判定，**不用随机源、
 *         不用系统时钟种子**），最多试 `kFactorMaxPrimeTries` 个；
 *      ② Cantor–Zassenhaus 的等次数分裂：平移量按 `c = 0, 1, 2, …` 依次试，
 *         最多试 `kFactorMaxShiftTries` 次 ⇒ 同一输入必得同一分解；
 *      ③ 碎片分组的枚举顺序固定（组大小升序 + 下标升序）⇒ 可复现。
 *
 *      **R4 `F_p[x]` 的算术不另写一份**：本文件对模多项式的加乘除与 GCD 一律走
 *      **公共面** `XmNumberTheory_FieldPolyMul` / `FieldPolyDivMod` /
 *      `FieldPolyGcd`（`Field/FpPoly.cpp` 已落地的那一份）⇒ 全层只有一份模多项式
 *      算术，不会漂移。本文件只补**指数化**（平方-乘法）与**矩阵消元**这两类
 *      「算法驱动」，它们不是模多项式算术本身。
 *
 *      **R5 诚实边界（必须写明，不得粉饰）**：
 *      ① **模数上界**：模 `p` 必须同时满足 `p > 2·A_bound·B_bound`（唯一性条件）
 *         与 `p < 2^32`（`F_p[x]` 的系数是 `uint32`）⇒ **系数大或次数高时本入口
 *         返回 `XM_UNSUPPORTED`**（能力边界，**不是**缺陷，也不是"算错了"）。
 *         05 篇 §5 已登记「内置 `Z[x]` 因式分解在**大系数**下的性能**未做实测
 *         基准**」⇒ 本实现**同样不承诺**大系数下的可用性。
 *      ② **次数上界**：模多项式的次数上限 `kFactorMaxDeg = 32`（Berlekamp 矩阵
 *         按 `O(n³)` 求解 ⇒ `n ≤ 32` 时矩阵 ≤ 32×32）⇒ 超出返回 `XM_UNSUPPORTED`。
 *      ③ **碎片分组的组合预算**：分组搜索是**指数级**的 ⇒ 硬上界
 *         `kFactorMaxGroupTries = 4096` 次试探、单组 ≤ `kFactorMaxGroupSize = 8` 片
 *         ⇒ 预算耗尽返回 `XM_UNSUPPORTED`（**不**返回「猜的」分解）。碎片数 =
 *         原式在模 `p` 下的不可约因子数（Berlekamp 核维数）⇒ 碎片多时成本上升。
 *      ④ **Whyte 算法不进默认路径**（05 篇 §4.2 纪律 9：未核验 ⇒ 不用）；本文件
 *         也**不**引用任何未经核验的文献结论。
 *
 *      **R6 失败不留半成品**：所有出参（`factors` / `count` / `leadNum` /
 *      `leadDen`）在失败路径上**保持调用前的值不变**（22 篇 §3.1）⇒ 唯一例外是
 *      `XM_OVERFLOW` 按两段式房规写 `*count`（需求数），其余失败**一个字段都不写**。
 *------------------------------------------------------------------------------
 *  依赖:   numtheory/internal/poly、numtheory/internal/alloc、numtheory/internal/field、
 *          numtheory/polyfactor（公共头）、numtheory/field（公共头）、arith/bigint、
 *          core/status
 *  导出:   XmNumberTheory_PolyFactor
 *  不变量: 输出因子恒**首一**且按**次数升序、同次数按系数字典序**；恒等式
 *          `a == (leadNum/leadDen) · ∏ factors[i]` 在 `Q[x]` 上精确成立；
 *          失败路径不改写出参（`XM_OVERFLOW` 只写需求数）
 *  线程:   confined（输出句柄由调用方独占；无全局可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-24  rev1  初版（W-I：L1 完整不可约因式分解 —— Berlekamp +
 *                     Cantor–Zassenhaus；公共面只增不改）
 *      2026-10-25  rev2  W-N6c：整改 `XmNumberTheory_PolyFactor` 的**失败路径
 *                     写出参**违规（26 篇 A-171 的 L1 一条）：① 查询模式先写
 *                     `*count`、后复制首项系数（可 `XM_OOM`）；② 填充模式先把
 *                     `factors[i]` 拷进调用方数组、后复制首项系数 ⇒ 失败时留下
 *                     半成品 ⇒ 改为**内部工作区算完 → 最后一次性提交**
 *                     （22 篇 §3.1）。**公共签名与 ABI 零漂移**（只改实现）
 *============================================================================*/
#include "NumberTheory/Internal/Alloc.hpp"
#include "NumberTheory/Internal/Field.hpp"
#include "NumberTheory/Internal/Poly.hpp"

#include "XMath/Arith/BigInt.h"
#include "XMath/Core/Status.h"
#include "XMath/NumberTheory/Field.h"
#include "XMath/NumberTheory/Poly.h"
#include "XMath/NumberTheory/PolyFactor.h"

#include <cstdint>

namespace {

using xm::numtheory::XmI_Buffer;
using xm::numtheory::XmI_InvMod;
using xm::numtheory::XmI_MulMod;
using xm::numtheory::XmI_SubMod;
using xm::numtheory::XmI_BigIsOne;
using xm::numtheory::XmI_BigIsZero;
using xm::numtheory::XmI_GcdBig;
using xm::numtheory::XmI_PolyAlloc;
using xm::numtheory::XmI_PolyCoeff;
using xm::numtheory::XmI_PolyContentInt;
using xm::numtheory::XmI_PolyCopy;
using xm::numtheory::XmI_PolyDegree;
using xm::numtheory::XmI_PolyDivMod;
using xm::numtheory::XmI_PolyFree;
using xm::numtheory::XmI_PolyHandleFree;
using xm::numtheory::XmI_PolyHandleNew;
using xm::numtheory::XmI_PolyMul;
using xm::numtheory::XmI_PolyPrimitiveInt;
using xm::numtheory::XmI_PolyScale;
using xm::numtheory::XmI_PolySetCoeff;
using xm::numtheory::XmI_PolySub;
using xm::numtheory::XmI_PolyToInteger;
using xm::numtheory::XmI_RatCmp;

/* ── 能力边界常量（全部是**可预知**的边界，不是缺陷）──────────────────────── */

/** 模多项式的次数上限（Berlekamp 矩阵按 `O(n³)` 求解 ⇒ 矩阵 ≤ 32×32） */
constexpr int32_t kFactorMaxDeg = 32;
/** 中间缓冲长度（乘法结果最长 `2n-1` ⇒ `2·kFactorMaxDeg+4` 足够） */
constexpr int32_t kFactorBufSize = 2 * kFactorMaxDeg + 4;
/** 大指数的肢数上限（`p^d` 的位长 ≤ `32·d` ≤ 1024 ⇒ 40 肢足够） */
constexpr int32_t kFactorMaxLimbs = 40;
/** Cantor–Zassenhaus 等次数分裂的试 `c` 次数上限（确定性序列 `c = 0,1,2,…`） */
constexpr int32_t kFactorMaxShiftTries = 64;
/** 模 `p` 的素数搜索预算（试这么多个素数仍找不到合格模数 ⇒ `XM_UNSUPPORTED`） */
constexpr int32_t kFactorMaxPrimeTries = 64;
/** 模 `p` 的上界（`F_p[x]` 的系数是 `uint32` ⇒ `p < 2^32`） */
constexpr uint64_t kFactorPrimeLimit = 4294967296ull;

/* ── `F_p[x]` 的定长数组形态 ──────────────────────────────────────────────── */

/**
 * `F_p[x]` 的定长数组形态（系数**低次在前**；`n == 0` ⇒ 零多项式）
 * @note 定长而非动态：`kFactorMaxDeg = 32` 已给出次数上界 ⇒ 中间量可落栈上，
 *       **零分配** ⇒ 本文件的模多项式路径没有 `XM_OOM` 分支。
 */
struct FPoly {
    uint32_t c[kFactorBufSize]; ///< 系数数组（低次在前）
    int32_t n = 0;              ///< 有效系数个数（0 ⇒ 零多项式）
};

/** DDF 的一组因子（组内所有因子的**次数相同**） */
struct FpGroup {
    FPoly prod;        ///< 组内各因子的乘积
    int32_t degree = 0;///< 组内每个因子的次数
};

/** 构造 `F_p[x]` 视图（**零初始化** ⇒ 版本化结构的 `reserved` 恒为 0） */
XmFPolyView MakeView(uint32_t p, const uint32_t* coeffs, int32_t count)
{
    XmFPolyView v = {};
    v.structSize = static_cast<int32_t>(sizeof(XmFPolyView));
    v.p = p;
    v.count = count;
    v.coeffs = coeffs;
    return v;
}

/** 构造 `F_p[x]` 输出缓冲（**零初始化**；容量给足 ⇒ 不触发 `XM_OVERFLOW`） */
XmFPolyBuf MakeBuf(uint32_t* data, int32_t cap)
{
    XmFPolyBuf b = {};
    b.structSize = static_cast<int32_t>(sizeof(XmFPolyBuf));
    b.data = data;
    b.cap = cap;
    return b;
}

/** `F_p[x]` 乘法（**复用公共面** ⇒ 层内只有一份模多项式算术） */
XmStatus FpMul(uint32_t p, const uint32_t* a, int32_t na, const uint32_t* b, int32_t nb, FPoly* out)
{
    const XmFPolyView va = MakeView(p, a, na);
    const XmFPolyView vb = MakeView(p, b, nb);
    XmFPolyBuf ob = MakeBuf(out->c, kFactorBufSize);
    const XmStatus st = XmNumberTheory_FieldPolyMul(&va, &vb, &ob);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    out->n = ob.count;
    return XM_OK;
}

/** `F_p[x]` 带余除法（**复用公共面**） */
XmStatus FpDivMod(uint32_t p, const uint32_t* a, int32_t na, const uint32_t* b, int32_t nb, FPoly* quotient,
                   FPoly* remainder)
{
    const XmFPolyView va = MakeView(p, a, na);
    const XmFPolyView vb = MakeView(p, b, nb);
    XmFPolyBuf qb = MakeBuf(quotient->c, kFactorBufSize);
    XmFPolyBuf rb = MakeBuf(remainder->c, kFactorBufSize);
    const XmStatus st = XmNumberTheory_FieldPolyDivMod(&va, &vb, &qb, &rb);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    quotient->n = qb.count;
    remainder->n = rb.count;
    return XM_OK;
}

/** `F_p[x]` 的 GCD（**复用公共面**；公共面返回**首一** GCD） */
XmStatus FpGcd(uint32_t p, const uint32_t* a, int32_t na, const uint32_t* b, int32_t nb, FPoly* out)
{
    const XmFPolyView va = MakeView(p, a, na);
    const XmFPolyView vb = MakeView(p, b, nb);
    XmFPolyBuf ob = MakeBuf(out->c, kFactorBufSize);
    const XmStatus st = XmNumberTheory_FieldPolyGcd(&va, &vb, &ob);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    out->n = ob.count;
    return XM_OK;
}

/** `F_p[x]` 的模幂（指数为 32 位；平方-乘法） */
XmStatus FpPowModU32(uint32_t p, const uint32_t* a, int32_t na, uint32_t e, const uint32_t* f, int32_t nf,
                      FPoly* out)
{
    FPoly base;
    FPoly acc;
    FPoly quotient;
    FPoly remainder;
    XmStatus st = FpDivMod(p, a, na, f, nf, &quotient, &remainder);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    base = remainder;
    const uint32_t one[1] = {1u % p};
    st = FpMul(p, one, 1, one, 1, &acc);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    uint32_t exp = e;
    while (exp > 0u) {
        if ((exp & 1u) != 0u) {
            FPoly prod;
            st = FpMul(p, acc.c, acc.n, base.c, base.n, &prod);
            if (!XM_SUCCEEDED(st)) {
                return st;
            }
            st = FpDivMod(p, prod.c, prod.n, f, nf, &quotient, &remainder);
            if (!XM_SUCCEEDED(st)) {
                return st;
            }
            acc = remainder;
        }
        exp >>= 1u;
        if (exp == 0u) {
            break;
        }
        FPoly sq;
        st = FpMul(p, base.c, base.n, base.c, base.n, &sq);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        st = FpDivMod(p, sq.c, sq.n, f, nf, &quotient, &remainder);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        base = remainder;
    }
    out->n = acc.n;
    for (int32_t i = 0; i < acc.n; ++i) {
        out->c[i] = acc.c[i];
    }
    return XM_OK;
}

/**
 * `F_p[x]` 的模幂（**指数以肢数组给出** ⇒ `(p^d - 1)/2` 这类指数不必落进 64 位）
 * @param[in] eLimbs   指数的肢数组（低肢在前）
 * @param[in] eLimbCount 有效肢数
 */
XmStatus FpPowModBig(uint32_t p, const uint32_t* a, int32_t na, const uint32_t* eLimbs, int32_t eLimbCount,
                      const uint32_t* f, int32_t nf, FPoly* out)
{
    int32_t top = -1;
    for (int32_t j = eLimbCount - 1; j >= 0; --j) {
        if (eLimbs[j] != 0u) {
            for (int32_t b = 31; b >= 0; --b) {
                if (((eLimbs[j] >> b) & 1u) != 0u) {
                    top = (j * 32) + b;
                    break;
                }
            }
            break;
        }
    }
    FPoly quotient;
    FPoly remainder;
    if (top < 0) {
        /* 指数 0 ⇒ 结果 1（模 f） */
        const uint32_t one[1] = {1u % p};
        FPoly acc;
        XmStatus st = FpMul(p, one, 1, one, 1, &acc);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        st = FpDivMod(p, acc.c, acc.n, f, nf, &quotient, &remainder);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        out->n = remainder.n;
        for (int32_t i = 0; i < remainder.n; ++i) {
            out->c[i] = remainder.c[i];
        }
        return XM_OK;
    }
    FPoly base;
    XmStatus st = FpDivMod(p, a, na, f, nf, &quotient, &remainder);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    base = remainder;
    const uint32_t one[1] = {1u % p};
    FPoly acc;
    st = FpMul(p, one, 1, one, 1, &acc);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    st = FpDivMod(p, acc.c, acc.n, f, nf, &quotient, &remainder);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    acc = remainder;
    for (int32_t bit = top; bit >= 0; --bit) {
        FPoly sq;
        st = FpMul(p, acc.c, acc.n, acc.c, acc.n, &sq);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        st = FpDivMod(p, sq.c, sq.n, f, nf, &quotient, &remainder);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        acc = remainder;
        if (((eLimbs[bit / 32] >> (bit % 32)) & 1u) != 0u) {
            FPoly prod;
            st = FpMul(p, acc.c, acc.n, base.c, base.n, &prod);
            if (!XM_SUCCEEDED(st)) {
                return st;
            }
            st = FpDivMod(p, prod.c, prod.n, f, nf, &quotient, &remainder);
            if (!XM_SUCCEEDED(st)) {
                return st;
            }
            acc = remainder;
        }
    }
    out->n = acc.n;
    for (int32_t i = 0; i < acc.n; ++i) {
        out->c[i] = acc.c[i];
    }
    return XM_OK;
}

/** 计算 `(p^d - 1)/2` 的肢数组（`p` 为奇素数 ⇒ `p^d` 为奇 ⇒ 减 1 不借位） */
XmStatus ComputeHalfPMinus1(uint32_t p, int32_t d, uint32_t* limbs, int32_t* limbCount)
{
    for (int32_t j = 0; j < kFactorMaxLimbs; ++j) {
        limbs[j] = 0u;
    }
    limbs[0] = 1u;
    for (int32_t i = 0; i < d; ++i) {
        uint64_t carry = 0u;
        for (int32_t j = 0; j < kFactorMaxLimbs; ++j) {
            const uint64_t cur = (static_cast<uint64_t>(limbs[j]) * static_cast<uint64_t>(p)) + carry;
            limbs[j] = static_cast<uint32_t>(cur & 0xFFFFFFFFull);
            carry = cur >> 32;
        }
        if (carry != 0u) {
            return XM_UNSUPPORTED; /* `p^d` 超出肢数组容量（次数上界之外） */
        }
    }
    limbs[0] -= 1u; /* `p^d` 为奇 ⇒ `limbs[0]` 为奇 ⇒ 不借位 */
    for (int32_t j = 0; j + 1 < kFactorMaxLimbs; ++j) {
        limbs[j] = (limbs[j] >> 1) | (limbs[j + 1] << 31);
    }
    limbs[kFactorMaxLimbs - 1] >>= 1;
    int32_t n = kFactorMaxLimbs;
    while ((n > 1) && (limbs[n - 1] == 0u)) {
        --n;
    }
    *limbCount = n;
    return XM_OK;
}

/**
 * Berlekamp 矩阵的零空间维数（= `f` 的**不可约因子个数**；`f` 平方自由时成立）
 * @note 矩阵 `Q` 的第 `i` 行 = `(x^p · x^i) mod f` 的系数；核 = `Q - I` 的零空间
 *       = Berlekamp 子代数 `{ b ∈ F_p[x]/(f) : b^p = b }`。
 */
XmStatus FpBerlekampNullity(uint32_t p, const FPoly& f, int32_t* nullity)
{
    const int32_t n = f.n - 1;
    const uint32_t x[2] = {0u, 1u};
    FPoly xp;
    XmStatus st = FpPowModU32(p, x, 2, p, f.c, f.n, &xp);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    uint32_t mat[kFactorMaxDeg][kFactorMaxDeg];
    /* ⚠ **矩阵的构造方向**：`A[i][j]` = `x^(p·i) mod f` 的 `x^j` 系数（即 Frobenius
       映射 `φ(g) = g^p mod f` 在基 `{1, x, …, x^(n-1)}` 下的**转置**矩阵）。
       `x^(p·i)` 用**连乘**递推：`c_0 = 1`、`c_{i+1} = (x^p mod f) · c_i mod f`。
       ⚠ 若误写成 `x^(p+i)`（少一个乘号语义），核的维数会算错 ⇒ 与分裂所得因子数
       不符 ⇒ 交叉核对必然报红。*/
    FPoly c;
    c.c[0] = 1u % p;
    c.n = 1; /* c_0 = 1 */
    FPoly quotient;
    FPoly remainder;
    for (int32_t i = 0; i < n; ++i) {
        for (int32_t j = 0; j < n; ++j) {
            mat[i][j] = (j < c.n) ? c.c[j] : 0u;
        }
        mat[i][i] = XmI_SubMod(mat[i][i], 1u, p);
        if ((i + 1) < n) {
            FPoly prod;
            st = FpMul(p, xp.c, xp.n, c.c, c.n, &prod);
            if (!XM_SUCCEEDED(st)) {
                return st;
            }
            st = FpDivMod(p, prod.c, prod.n, f.c, f.n, &quotient, &remainder);
            if (!XM_SUCCEEDED(st)) {
                return st;
            }
            c = remainder;
        }
    }
    /* 高斯消元 ⇒ 秩 ⇒ 零空间维数 = n - 秩 */
    int32_t rank = 0;
    for (int32_t col = 0; (col < n) && (rank < n); ++col) {
        int32_t pivot = -1;
        for (int32_t r = rank; r < n; ++r) {
            if (mat[r][col] != 0u) {
                pivot = r;
                break;
            }
        }
        if (pivot < 0) {
            continue;
        }
        for (int32_t j = 0; j < n; ++j) {
            const uint32_t t = mat[rank][j];
            mat[rank][j] = mat[pivot][j];
            mat[pivot][j] = t;
        }
        uint32_t inv = 0u;
        if (!XmI_InvMod(mat[rank][col], p, &inv)) {
            return XM_NUMERIC;
        }
        for (int32_t j = 0; j < n; ++j) {
            mat[rank][j] = XmI_MulMod(mat[rank][j], inv, p);
        }
        for (int32_t r = 0; r < n; ++r) {
            if ((r == rank) || (mat[r][col] == 0u)) {
                continue;
            }
            const uint32_t factor = mat[r][col];
            for (int32_t j = 0; j < n; ++j) {
                mat[r][j] = XmI_SubMod(mat[r][j], XmI_MulMod(factor, mat[rank][j], p), p);
            }
        }
        ++rank;
    }
    *nullity = n - rank;
    return XM_OK;
}

/**
 * 不同次数分解（DDF）：把 `f`（**首一、平方自由**）拆成「组内次数相同」的因子组
 * @note 第 `d` 轮取出的组恰好是「次数**恰为** `d`」的因子之积（次数整除 `d`
 *       且次数整除更小的正整数者已在更早的轮次被取走）。
 */
XmStatus FpDistinctDegree(uint32_t p, const FPoly& f, XmI_Buffer<FpGroup>* groups)
{
    FPoly rem = f;
    FPoly h;
    FPoly quotient;
    FPoly remainder;
    h.c[0] = 0u;
    h.c[1] = 1u;
    h.n = 2; /* h = x */
    for (int32_t d = 1; rem.n > 1; ++d) {
        if (d > kFactorMaxDeg) {
            return XM_UNSUPPORTED;
        }
        FPoly hp;
        XmStatus st = FpPowModU32(p, h.c, h.n, p, rem.c, rem.n, &hp);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        h = hp;
        /* g = gcd(rem, h - x) */
        FPoly diff;
        diff.n = (h.n > 2) ? h.n : 2;
        for (int32_t j = 0; j < diff.n; ++j) {
            diff.c[j] = (j < h.n) ? h.c[j] : 0u;
        }
        diff.c[1] = XmI_SubMod(diff.c[1], 1u, p);
        FPoly g;
        st = FpGcd(p, rem.c, rem.n, diff.c, diff.n, &g);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        if (g.n > 1) {
            FpGroup grp;
            grp.prod = g;
            grp.degree = d;
            st = groups->PushBack(grp);
            if (!XM_SUCCEEDED(st)) {
                return st;
            }
            FPoly next;
            st = FpDivMod(p, rem.c, rem.n, g.c, g.n, &quotient, &remainder);
            if (!XM_SUCCEEDED(st)) {
                return st;
            }
            rem = quotient;
            st = FpDivMod(p, h.c, h.n, rem.c, rem.n, &quotient, &remainder);
            if (!XM_SUCCEEDED(st)) {
                return st;
            }
            h = remainder;
        }
    }
    return XM_OK;
}

/**
 * 等次数分裂（EDS）：把一组「次数相同」的因子拆成**不可约**因子
 * @note 确定性：Cantor–Zassenhaus 的随机平移量换成 `c = 0, 1, 2, …` 的固定序列
 *       ⇒ 同一输入必得同一分解（03 篇 §6）。
 */
XmStatus FpEqualDegreeSplit(uint32_t p, const FPoly& g, int32_t d, XmI_Buffer<FPoly>* out)
{
    if (g.n <= 1) {
        return XM_OK;
    }
    if ((g.n - 1) == d) {
        /* 次数已等于单个不可约因子的次数 ⇒ 本身就是不可约因子 */
        return out->PushBack(g);
    }
    uint32_t eLimbs[kFactorMaxLimbs];
    int32_t eLimbCount = 0;
    XmStatus st = ComputeHalfPMinus1(p, d, eLimbs, &eLimbCount);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    const int32_t maxTries = (static_cast<int64_t>(kFactorMaxShiftTries) < static_cast<int64_t>(p))
                                 ? kFactorMaxShiftTries
                                 : static_cast<int32_t>(p);
    for (int32_t c = 0; c < maxTries; ++c) {
        uint32_t base[2];
        base[0] = static_cast<uint32_t>(c) % p;
        base[1] = 1u % p;
        FPoly h;
        st = FpPowModBig(p, base, 2, eLimbs, eLimbCount, g.c, g.n, &h);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        /* ⚠ Cantor–Zassenhaus 的**正确**判据是 `u = gcd(h - 1, g)`（**不是** `gcd(h, g)`）。
           理由：`a^(p^d-1) ≡ 1 (mod g)` ⇒ `(h-1)(h+1) ≡ 0 (mod g)` ⇒ `g` 的各个不可约
           因子按 `h` 取 `+1` 或 `-1` 分到两侧 ⇒ `gcd(h-1, g)` 是 `g` 的**真**因子。
           用 `gcd(h, g)` 时 `h` 通常是单位 ⇒ 永远分裂不了（次数 ≥ 2 的组必失败）。*/
        FPoly hm1;
        hm1.n = (h.n > 0) ? h.n : 1;
        for (int32_t i = 0; i < h.n; ++i) {
            hm1.c[i] = h.c[i];
        }
        if (h.n == 0) {
            hm1.c[0] = 0u;
        }
        hm1.c[0] = XmI_SubMod(hm1.c[0], 1u, p);
        FPoly u;
        st = FpGcd(p, hm1.c, hm1.n, g.c, g.n, &u);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        if ((u.n <= 1) || (u.n >= g.n)) {
            continue; /* 未分裂 ⇒ 换下一个 c */
        }
        FPoly quotient;
        FPoly remainder;
        st = FpDivMod(p, g.c, g.n, u.c, u.n, &quotient, &remainder);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        const FPoly v = quotient;
        st = FpEqualDegreeSplit(p, u, d, out);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        return FpEqualDegreeSplit(p, v, d, out);
    }
    /* 试 c 次数耗尽仍不能分裂 ⇒ 如实报告（不返回「不可约」的猜测） */
    return XM_CONVERGENCE;
}

/**
 * `F_p[x]` 上**首一、平方自由**多项式的完整不可约分解
 * @note 流程：Berlekamp（矩阵求核 ⇒ 因子个数）→ DDF（按次数分组）→ EDS（组内分裂）
 *       ⇒ 三步的因子个数**互为交叉核对**（不一致 ⇒ `XM_NUMERIC`，内部不变量被破坏）。
 */
XmStatus FpFactorSquarefree(uint32_t p, const FPoly& f, XmI_Buffer<FPoly>* factors)
{
    int32_t expected = 0;
    XmStatus st = FpBerlekampNullity(p, f, &expected);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    XmI_Buffer<FpGroup> groups;
    st = FpDistinctDegree(p, f, &groups);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    for (size_t i = 0; i < groups.Size(); ++i) {
        st = FpEqualDegreeSplit(p, groups[i].prod, groups[i].degree, factors);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
    }
    if (static_cast<int32_t>(factors->Size()) != expected) {
        /* Berlekamp 核维数与实际分裂出的因子数不符 ⇒ 内部一致性被破坏 */
        return XM_NUMERIC;
    }
    return XM_OK;
}

/* ── 素数与模数选择（**确定性**：不用随机源、不用时钟种子）────────────────── */

/** `uint64` 的试除素性判定（确定性；只用于 32 位量级 ⇒ 试除到 `sqrt(n)` 足够） */
bool IsPrimeU64(uint64_t n)
{
    if (n < 2ull) {
        return false;
    }
    if ((n % 2ull) == 0ull) {
        return (n == 2ull);
    }
    for (uint64_t d = 3ull; (d * d) <= n; d += 2ull) {
        if ((n % d) == 0ull) {
            return false;
        }
    }
    return true;
}

/** 从 `n` 起找下一个素数（**确定性**；找不到则返回 `kFactorPrimeLimit`） */
uint64_t NextPrimeU64(uint64_t n)
{
    if (n < 2ull) {
        n = 2ull;
    }
    if ((n % 2ull) == 0ull) {
        ++n;
    }
    while (n < kFactorPrimeLimit) {
        if (IsPrimeU64(n)) {
            return n;
        }
        n += 2ull;
    }
    return kFactorPrimeLimit;
}

/** 把整系数多项式按模 `p` 取残（**空槽位 = 零系数**的不变量在此兑现） */
/**
 * 构造 `ip mod p`（系数低次在前；**末尾零系数被裁掉**）
 * @note 公共面的约定是「末项系数非零」⇒ 这里必须裁掉末尾零系数，
 *       否则降幂丢次数时会把「零首项」当成合法首项传给公共面。
 */
XmStatus BuildFpPoly(const XmPolyOpaque* ip, uint32_t p, FPoly* out)
{
    XmBigInt pBig = nullptr;
    XmStatus st = XmBigInt_FromU64(static_cast<uint64_t>(p), &pBig);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    out->n = ip->count;
    for (int32_t i = 0; i < ip->count; ++i) {
        if (ip->nums[i] == nullptr) {
            out->c[i] = 0u; /* 空槽位 = 零系数 */
            continue;
        }
        XmBigInt rem = nullptr;
        st = XmBigInt_Mod(ip->nums[i], pBig, &rem);
        if (!XM_SUCCEEDED(st)) {
            (void)XmBigInt_Release(pBig);
            return st;
        }
        int32_t sign = 0;
        st = XmBigInt_Sign(rem, &sign);
        if (!XM_SUCCEEDED(st)) {
            (void)XmBigInt_Release(rem);
            (void)XmBigInt_Release(pBig);
            return st;
        }
        if (sign < 0) {
            /* 余数符号随被除数 ⇒ 负系数要加回 `p` 才落在 `[0, p)` */
            XmBigInt shifted = nullptr;
            st = XmBigInt_Add(rem, pBig, &shifted);
            (void)XmBigInt_Release(rem);
            if (!XM_SUCCEEDED(st)) {
                (void)XmBigInt_Release(pBig);
                return st;
            }
            rem = shifted;
        }
        uint64_t u = 0u;
        st = XmBigInt_ToU64(rem, &u);
        (void)XmBigInt_Release(rem);
        if (!XM_SUCCEEDED(st)) {
            (void)XmBigInt_Release(pBig);
            return st;
        }
        out->c[i] = static_cast<uint32_t>(u);
    }
    /* ⚠ `pBig` 在**循环外**释放：在循环内释放会让第二轮迭代用到已回收的句柄
       （use-after-free）——本仓历史上踩过同款缺陷。*/
    (void)XmBigInt_Release(pBig);
    int32_t n = out->n;
    while ((n > 0) && (out->c[n - 1] == 0u)) {
        --n; /* 裁掉末尾零系数 ⇒ 「末项系数非零」 */
    }
    out->n = n;
    return XM_OK;
}

/** 整系数多项式模 `p` 后是否**平方自由**（`gcd(f, f') == 1`） */
bool IsSquarefreeMod(uint32_t p, const FPoly& f)
{
    if (f.n <= 1) {
        return true;
    }
    FPoly deriv;
    deriv.n = f.n - 1;
    for (int32_t i = 1; i < f.n; ++i) {
        deriv.c[i - 1] = XmI_MulMod(static_cast<uint32_t>(i) % p, f.c[i], p);
    }
    FPoly g;
    if (!XM_SUCCEEDED(FpGcd(p, f.c, f.n, deriv.c, deriv.n, &g))) {
        return false;
    }
    return (g.n == 1) && (g.c[0] == 1u);
}

/**
 * 取「下一个候选模数」：从 `start` 起的下一个素数（**不做**平方自由检查）
 * @note 确定性：素数序列固定 ⇒ 同一输入必得同一模数候选序列（03 篇 §6）。
 */
XmStatus NextCandidatePrime(uint64_t start, uint64_t* outP)
{
    if (outP == nullptr) {
        return XM_BAD_PARAM;
    }
    const uint64_t cand = NextPrimeU64(start);
    if (cand >= kFactorPrimeLimit) {
        return XM_UNSUPPORTED; /* 32 位模数边界内已无素数 ⇒ 能力边界 */
    }
    *outP = cand;
    return XM_OK;
}

/**
 * 判据：降幂是否**保次数**（`p ∤ lc(ip)`）
 * @note `p | lc(ip)` ⇒ 首项系数被 `p` 吃掉 ⇒ 次数丢失 ⇒ 模 `p` 的分解**不是**原式的分解
 *       （有理重构会取回伪因子）⇒ 这样的模数必须排除。
 */
bool LeadingCoeffSurvives(const XmBigInt lc, uint32_t p)
{
    XmBigInt pBig = nullptr;
    XmBigInt rem = nullptr;
    if (!XM_SUCCEEDED(XmBigInt_FromU64(static_cast<uint64_t>(p), &pBig))) {
        return false;
    }
    const XmStatus st = XmBigInt_Mod(lc, pBig, &rem);
    (void)XmBigInt_Release(pBig);
    if (!XM_SUCCEEDED(st)) {
        return false;
    }
    const bool zero = XmI_BigIsZero(rem);
    (void)XmBigInt_Release(rem);
    return !zero;
}

/* ── 有理重构（把模 `p` 的因子取回 `Q[x]`）──────────────────────────────── */

/**
 * 有理重构：给定素数 `m`、残类 `r ∈ [0, m)` 与界 `aBound`（分子绝对值）/
 * `bBound`（分母），求**既约**分数 `a/b` 使 `a ≡ r·b (mod m)`、`|a| ≤ aBound`、
 * `1 ≤ b ≤ bBound`。
 * @note 唯一性：若 `m > 2·aBound·bBound`，则满足上述条件的既约分数**至多一个**
 *       （两个不同的 `a/b` 与 `a'/b'` 会给出 `|a·b' - a'·b| ≤ 2·aBound·bBound < m`
 *       且该式被 `m` 整除 ⇒ 只能为 0 ⇒ 两分数相等，矛盾）⇒ 实现取扩展欧几里得
 *       序列中**第一个**满足 `|u| ≤ aBound` 的对即可。
 */
XmStatus RationalReconstruct(const XmBigInt m, const XmBigInt r, const XmBigInt aBound,
                              const XmBigInt bBound, XmBigInt* outNum, XmBigInt* outDen)
{
    XmBigInt uPrev = nullptr;
    XmBigInt uCur = nullptr;
    XmBigInt xPrev = nullptr;
    XmBigInt xCur = nullptr;
    XmStatus st = XmBigInt_Copy(m, &uPrev);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    st = XmBigInt_Copy(r, &uCur);
    if (!XM_SUCCEEDED(st)) {
        (void)XmBigInt_Release(uPrev);
        return st;
    }
    st = XmBigInt_FromI64(0, &xPrev);
    if (!XM_SUCCEEDED(st)) {
        (void)XmBigInt_Release(uPrev);
        (void)XmBigInt_Release(uCur);
        return st;
    }
    st = XmBigInt_FromI64(1, &xCur);
    if (!XM_SUCCEEDED(st)) {
        (void)XmBigInt_Release(uPrev);
        (void)XmBigInt_Release(uCur);
        (void)XmBigInt_Release(xPrev);
        return st;
    }
    /* 扩展欧几里得：不变式 `uCur ≡ xCur·r (mod m)`、`uPrev ≡ xPrev·r (mod m)` */
    bool found = false;
    XmStatus loopSt = XM_OK;
    while (true) {
        XmBigInt absCur = nullptr;
        loopSt = XmBigInt_Abs(uCur, &absCur);
        if (!XM_SUCCEEDED(loopSt)) {
            break;
        }
        int32_t le = 0;
        loopSt = XmBigInt_Cmp(absCur, aBound, &le);
        (void)XmBigInt_Release(absCur);
        if (!XM_SUCCEEDED(loopSt)) {
            break;
        }
        if (le <= 0) {
            found = true;
            break;
        }
        int32_t isZero = 0;
        loopSt = XmBigInt_IsZero(uCur, &isZero);
        if (!XM_SUCCEEDED(loopSt)) {
            break;
        }
        if (isZero != 0) {
            break;
        }
        XmBigInt q = nullptr;
        loopSt = XmBigInt_Div(uPrev, uCur, &q);
        if (!XM_SUCCEEDED(loopSt)) {
            break;
        }
        XmBigInt qv = nullptr;
        loopSt = XmBigInt_Mul(q, uCur, &qv);
        if (!XM_SUCCEEDED(loopSt)) {
            (void)XmBigInt_Release(q);
            break;
        }
        XmBigInt uNext = nullptr;
        loopSt = XmBigInt_Sub(uPrev, qv, &uNext);
        (void)XmBigInt_Release(qv);
        if (!XM_SUCCEEDED(loopSt)) {
            (void)XmBigInt_Release(q);
            break;
        }
        XmBigInt qx = nullptr;
        loopSt = XmBigInt_Mul(q, xCur, &qx);
        /* ⚠ `q` 必须活到**这里**：`XmBigInt_Release` 会**释放句柄**（不是引用计数），
           先释放再 `XmBigInt_Mul(q, xCur, &qx)` = use-after-free ⇒ 段错误
           （本仓踩过的同款缺陷：先释放后使用）。*/
        (void)XmBigInt_Release(q);
        if (!XM_SUCCEEDED(loopSt)) {
            (void)XmBigInt_Release(uNext);
            break;
        }
        XmBigInt xNext = nullptr;
        loopSt = XmBigInt_Sub(xPrev, qx, &xNext);
        (void)XmBigInt_Release(qx);
        if (!XM_SUCCEEDED(loopSt)) {
            (void)XmBigInt_Release(uNext);
            break;
        }
        (void)XmBigInt_Release(uPrev);
        (void)XmBigInt_Release(xPrev);
        uPrev = uCur;
        uCur = uNext;
        xPrev = xCur;
        xCur = xNext;
    }
    (void)XmBigInt_Release(uPrev);
    (void)XmBigInt_Release(xPrev);
    /* ⚠ `xCur` **不能**在此释放：下面要用它算候选的分子/分母（先释放再用 = use-after-free）。*/
    if (!found) {
        (void)XmBigInt_Release(uCur);
        (void)XmBigInt_Release(xCur);
        return XM_SUCCEEDED(loopSt) ? XM_CONVERGENCE : loopSt;
    }
    /* 候选：`a = ±uCur`、`b = |xCur|`（`xCur` 的符号决定同余的方向） */
    int32_t xSign = 0;
    st = XmBigInt_Sign(xCur, &xSign);
    if (!XM_SUCCEEDED(st)) {
        (void)XmBigInt_Release(uCur);
        (void)XmBigInt_Release(xCur);
        return st;
    }
    XmBigInt a = nullptr;
    XmBigInt b = nullptr;
    if (xSign >= 0) {
        st = XmBigInt_Copy(uCur, &a);
        if (!XM_SUCCEEDED(st)) {
            (void)XmBigInt_Release(uCur);
            (void)XmBigInt_Release(xCur);
            return st;
        }
        st = XmBigInt_Abs(xCur, &b);
    } else {
        st = XmBigInt_Neg(uCur, &a);
        if (!XM_SUCCEEDED(st)) {
            (void)XmBigInt_Release(uCur);
            (void)XmBigInt_Release(xCur);
            return st;
        }
        st = XmBigInt_Abs(xCur, &b);
    }
    (void)XmBigInt_Release(uCur);
    (void)XmBigInt_Release(xCur);
    if (!XM_SUCCEEDED(st)) {
        (void)XmBigInt_Release(a);
        return st;
    }
    /* 约分（`gcd(b, m) = 1` ⇒ 约分不破坏同余） */
    XmBigInt g = nullptr;
    st = XmI_GcdBig(a, b, &g);
    if (!XM_SUCCEEDED(st)) {
        (void)XmBigInt_Release(a);
        (void)XmBigInt_Release(b);
        return st;
    }
    int32_t gZero = 0;
    st = XmBigInt_IsZero(g, &gZero);
    if (!XM_SUCCEEDED(st)) {
        (void)XmBigInt_Release(a);
        (void)XmBigInt_Release(b);
        (void)XmBigInt_Release(g);
        return st;
    }
    if (gZero == 0) {
        XmBigInt a2 = nullptr;
        XmBigInt b2 = nullptr;
        st = XmBigInt_Div(a, g, &a2);
        if (!XM_SUCCEEDED(st)) {
            (void)XmBigInt_Release(a);
            (void)XmBigInt_Release(b);
            (void)XmBigInt_Release(g);
            return st;
        }
        st = XmBigInt_Div(b, g, &b2);
        (void)XmBigInt_Release(a);
        (void)XmBigInt_Release(b);
        (void)XmBigInt_Release(g);
        if (!XM_SUCCEEDED(st)) {
            (void)XmBigInt_Release(a2);
            return st;
        }
        a = a2;
        b = b2;
    } else {
        (void)XmBigInt_Release(g);
    }
    /* 分母上界检查 */
    int32_t bCmp = 0;
    st = XmBigInt_Cmp(b, bBound, &bCmp);
    if (!XM_SUCCEEDED(st)) {
        (void)XmBigInt_Release(a);
        (void)XmBigInt_Release(b);
        return st;
    }
    if ((bCmp > 0) || XmI_BigIsZero(b)) {
        (void)XmBigInt_Release(a);
        (void)XmBigInt_Release(b);
        return XM_CONVERGENCE;
    }
    /* 同余自检：`a ≡ r·b (mod m)` */
    XmBigInt rb = nullptr;
    st = XmBigInt_Mul(r, b, &rb);
    if (!XM_SUCCEEDED(st)) {
        (void)XmBigInt_Release(a);
        (void)XmBigInt_Release(b);
        return st;
    }
    XmBigInt diff = nullptr;
    st = XmBigInt_Sub(a, rb, &diff);
    (void)XmBigInt_Release(rb);
    if (!XM_SUCCEEDED(st)) {
        (void)XmBigInt_Release(a);
        (void)XmBigInt_Release(b);
        return st;
    }
    XmBigInt rem = nullptr;
    st = XmBigInt_Mod(diff, m, &rem);
    (void)XmBigInt_Release(diff);
    if (!XM_SUCCEEDED(st)) {
        (void)XmBigInt_Release(a);
        (void)XmBigInt_Release(b);
        return st;
    }
    const bool congruent = XmI_BigIsZero(rem);
    (void)XmBigInt_Release(rem);
    if (!congruent) {
        (void)XmBigInt_Release(a);
        (void)XmBigInt_Release(b);
        return XM_CONVERGENCE;
    }
    *outNum = a;
    *outDen = b;
    return XM_OK;
}

/* ── `Q[x]` 上的递归分解 ─────────────────────────────────────────────────── */

/** `ceil(sqrt(n))`（`n` 为小正整数） */
int32_t CeilSqrt(int32_t n)
{
    int32_t s = 0;
    while (((s + 1) * (s + 1)) <= n) {
        ++s;
    }
    if ((s * s) < n) {
        ++s;
    }
    return s;
}

/** 释放因子列表（逐个释放内部表示） */
void FreeFactorList(XmI_Buffer<XmPolyOpaque>* list)
{
    for (size_t i = 0; i < list->Size(); ++i) {
        XmI_PolyFree(&list->Data()[i]);
    }
    list->Clear();
}

/**
 * 把一条**首一、平方自由**的有理系数多项式分解成首一不可约因子（`Q[x]`）
 * @param[in]  g   首一、平方自由的多项式（`Q[x]`）
 * @param[out] out 因子列表（首一不可约因子；**调用方负责释放**——**包括失败时**：
 *                     递归分解中前几个分组已成功推进 `out` 而后一个分组失败时，
                     `out` 里仍持有这些因子 ⇒ 调用方在失败出口必须逐个释放）
 */
XmStatus FactorSquareFreeMonic(const XmPolyOpaque* g, XmI_Buffer<XmPolyOpaque>* out);

/**
 * 把 `F_p[x]` 上的一条**首一不可约因子**有理重构回 `Q[x]`
 * @param[in]  gi     模 `p` 的首一不可约因子（系数低次在前）
 * @param[in]  p      模数（奇素数）
 * @param[in]  aBound 分子绝对值上界（Mignotte 界）
 * @param[in]  bBound 分母上界
 * @param[out] out    重构出的**首一**有理系数多项式（新建；失败时不写）
 * @note 有理重构在 `p > 2·aBound·bBound` 下**唯一** ⇒ 取回的系数**精确**。
 * @warning 模 `p` 的因子**未必**对应有理因子：某个有理因子在模 `p` 下分裂成多片时，
 *          逐片重构取回的是**伪因子** ⇒ 调用方必须做乘积校验（见 `FactorSquareFreeMonic`）。
 */
XmStatus LiftPiece(const FPoly& gi, uint32_t p, const XmBigInt aBound, const XmBigInt bBound,
                    XmPolyOpaque* out)
{
    if (out == nullptr) {
        return XM_BAD_PARAM;
    }
    XmBigInt pBig = nullptr;
    XmStatus st = XmBigInt_FromU64(static_cast<uint64_t>(p), &pBig);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    XmPolyOpaque fi = {};
    st = XmI_PolyAlloc(&fi, gi.n);
    if (!XM_SUCCEEDED(st)) {
        (void)XmBigInt_Release(pBig);
        return st;
    }
    for (int32_t j = 0; j < gi.n; ++j) {
        XmBigInt rBig = nullptr;
        st = XmBigInt_FromU64(static_cast<uint64_t>(gi.c[j]), &rBig);
        if (!XM_SUCCEEDED(st)) {
            XmI_PolyFree(&fi);
            (void)XmBigInt_Release(pBig);
            return st;
        }
        XmBigInt num = nullptr;
        XmBigInt den = nullptr;
        st = RationalReconstruct(pBig, rBig, aBound, bBound, &num, &den);
        (void)XmBigInt_Release(rBig);
        if (!XM_SUCCEEDED(st)) {
            XmI_PolyFree(&fi);
            (void)XmBigInt_Release(pBig);
            return st;
        }
        st = XmI_PolySetCoeff(&fi, j, num, den);
        if (!XM_SUCCEEDED(st)) {
            (void)XmBigInt_Release(num);
            (void)XmBigInt_Release(den);
            XmI_PolyFree(&fi);
            (void)XmBigInt_Release(pBig);
            return st;
        }
    }
    (void)XmBigInt_Release(pBig);
    *out = fi;
    return XM_OK;
}

/** 判据：两个有理系数多项式是否**精确相等**（`a - b` 是零多项式） */
bool PolyEqualExact(const XmPolyOpaque* a, const XmPolyOpaque* b)
{
    XmPolyOpaque diff = {};
    if (!XM_SUCCEEDED(XmI_PolySub(a, b, &diff))) {
        return false;
    }
    const bool same = (diff.count == 0);
    XmI_PolyFree(&diff);
    return same;
}

/**
 * 因子列表之积（`Q[x]`；新建）
 * @param[in]  items 因子数组（低次在前）
 * @param[in]  count 因子个数
 * @param[out] out   乘积（新建；失败时不写）
 */
XmStatus PolyProduct(const XmPolyOpaque* items, size_t count, XmPolyOpaque* out)
{
    if (out == nullptr) {
        return XM_BAD_PARAM;
    }
    XmPolyOpaque prod = {};
    XmStatus st = XmI_PolyAlloc(&prod, 1);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    XmBigInt oneNum = nullptr;
    XmBigInt oneDen = nullptr;
    st = XmBigInt_FromI64(1, &oneNum);
    if (XM_SUCCEEDED(st)) {
        st = XmBigInt_FromI64(1, &oneDen);
    }
    if (XM_SUCCEEDED(st)) {
        st = XmI_PolySetCoeff(&prod, 0, oneNum, oneDen);
        if (XM_SUCCEEDED(st)) {
            /* ⚠ `XmI_PolySetCoeff` **接管**句柄所有权 ⇒ 成功后**不得**再释放 */
            oneNum = nullptr;
            oneDen = nullptr;
        }
    }
    (void)XmBigInt_Release(oneNum);
    (void)XmBigInt_Release(oneDen);
    if (!XM_SUCCEEDED(st)) {
        XmI_PolyFree(&prod);
        return st;
    }
    for (size_t i = 0; i < count; ++i) {
        XmPolyOpaque next = {};
        st = XmI_PolyMul(&prod, &items[i], &next);
        XmI_PolyFree(&prod);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        prod = next;
    }
    *out = prod;
    return XM_OK;
}

/** 判据：`d` 是否**整除** `m`（`Q[x]` 上的精确整除） */
bool PolyDividesExact(const XmPolyOpaque* d, const XmPolyOpaque* m)
{
    if ((d == nullptr) || (m == nullptr)) {
        return false;
    }
    const int32_t dd = XmI_PolyDegree(d);
    const int32_t md = XmI_PolyDegree(m);
    if ((dd < 0) || (dd > md)) {
        return false; /* 零多项式不能作除数；次数不够也不能整除 */
    }
    XmPolyOpaque quotient = {};
    XmPolyOpaque remainder = {};
    const XmStatus st = XmI_PolyDivMod(m, d, &quotient, &remainder);
    const bool exact = XM_SUCCEEDED(st) && (remainder.count == 0);
    XmI_PolyFree(&quotient);
    XmI_PolyFree(&remainder);
    return exact;
}

/* ── 碎片分组（有理因子在模 `p` 下**分裂**时的必要环节）───────────────────── */

/** 分组搜索的预算（子集试探次数上限；超出 ⇒ `XM_UNSUPPORTED`） */
constexpr int32_t kFactorMaxGroupTries = 4096;
/** 单组最多含多少片（限制组合爆炸） */
constexpr int32_t kFactorMaxGroupSize = 8;

/** 分组搜索的工作区 */
struct GroupSearch {
    uint32_t p = 0u;                           ///< 模数
    const XmI_Buffer<FPoly>* pieces = nullptr; ///< 模 `p` 的碎片
    const XmPolyOpaque* g = nullptr;           ///< 原式（首一有理多项式）
    XmBigInt aBound = nullptr;                 ///< 分子上界
    XmBigInt bBound = nullptr;                 ///< 分母上界
    XmPolyOpaque factors[kFactorMaxDeg + 1];   ///< 已确定的有理因子（首一）
    int32_t factorCount = 0;                   ///< 已确定的因子个数
    int32_t tries = 0;                         ///< 子集试探计数（预算）
    bool overflow = false;                     ///< 预算耗尽
};

bool GroupSearchRun(GroupSearch* ws, uint32_t used);

/**
 * 试探一个候选组（`combo` = 碎片下标；`used` = 已用碎片位图）
 * @return 找到完整合法划分则返回 true
 */
bool GroupTrySet(GroupSearch* ws, const uint32_t* combo, int32_t comboCount, uint32_t used)
{
    if (ws->tries >= kFactorMaxGroupTries) {
        ws->overflow = true;
        return false;
    }
    ++ws->tries;
    /* 组的 `F_p` 乘积 */
    FPoly prod = {};
    prod.n = 1;
    prod.c[0] = 1u % ws->p;
    for (int32_t i = 0; i < comboCount; ++i) {
        const FPoly& piece = ws->pieces->Data()[combo[i]];
        FPoly next = {};
        const XmStatus st = FpMul(ws->p, prod.c, prod.n, piece.c, piece.n, &next);
        if (!XM_SUCCEEDED(st)) {
            return false;
        }
        prod = next;
    }
    /* 有理重构（组的乘积 ⇒ 该组对应的有理因子） */
    XmPolyOpaque lifted = {};
    if (!XM_SUCCEEDED(LiftPiece(prod, ws->p, ws->aBound, ws->bBound, &lifted))) {
        return false;
    }
    /* 整除判据：重构结果必须**整除**原式（否则这一组不对应有理因子） */
    if (!PolyDividesExact(&lifted, ws->g)) {
        XmI_PolyFree(&lifted);
        return false;
    }
    uint32_t mask = 0u;
    for (int32_t i = 0; i < comboCount; ++i) {
        mask |= (1u << combo[i]);
    }
    ws->factors[ws->factorCount] = lifted;
    ++ws->factorCount;
    if (GroupSearchRun(ws, used | mask)) {
        return true;
    }
    /* 回溯 */
    --ws->factorCount;
    XmI_PolyFree(&ws->factors[ws->factorCount]);
    return false;
}

/**
 * 枚举「从 `pool` 中再选 `need` 个」的全部组合（确定性：按索引升序）并逐个试探
 * @param[in]     pool      候选碎片下标（升序、无重复；**不含**必选的那一片）
 * @param[in]     poolCount 候选个数
 * @param[in]     need      还要选的个数
 * @param[in]     start     递归起点
 * @param[in,out] combo     当前组合（`combo[0]` 已放好必选的那一片）
 * @param[in,out] pos       当前已填个数
 * @param[in]     used      已用碎片位图
 * @return 找到完整合法划分则返回 true
 */
bool GroupCombos(GroupSearch* ws, const uint32_t* pool, int32_t poolCount, int32_t need, int32_t start,
                 uint32_t* combo, int32_t* pos, uint32_t used)
{
    if (*pos == (1 + need)) {
        return GroupTrySet(ws, combo, *pos, used);
    }
    const int32_t remain = 1 + need - *pos; /* 还要选几个 */
    for (int32_t i = start; i <= (poolCount - remain); ++i) {
        combo[*pos] = pool[i];
        ++(*pos);
        if (GroupCombos(ws, pool, poolCount, need, i + 1, combo, pos, used)) {
            return true;
        }
        --(*pos);
        if (ws->overflow) {
            return false;
        }
    }
    return false;
}

/** 分组搜索的主递归（`used` = 已用碎片位图） */
bool GroupSearchRun(GroupSearch* ws, uint32_t used)
{
    const size_t n = ws->pieces->Size();
    const uint32_t all = (n >= 32u) ? 0xFFFFFFFFu : ((1u << n) - 1u);
    if (used == all) {
        /* 全部碎片已分组 ⇒ 各组之积必须**精确**等于原式 */
        XmPolyOpaque prod = {};
        if (!XM_SUCCEEDED(PolyProduct(ws->factors, static_cast<size_t>(ws->factorCount), &prod))) {
            return false;
        }
        const bool same = PolyEqualExact(ws->g, &prod);
        XmI_PolyFree(&prod);
        return same;
    }
    /* 第一个未用的碎片（它必须属于下一组） */
    uint32_t pool[kFactorMaxDeg];
    int32_t poolCount = 0;
    int32_t first = -1;
    for (size_t i = 0; i < n; ++i) {
        if ((used & (1u << i)) == 0u) {
            if (first < 0) {
                first = static_cast<int32_t>(i);
            }
            pool[poolCount] = static_cast<uint32_t>(i);
            ++poolCount;
        }
    }
    /* 组的大小**升序**枚举 ⇒ 先试最细的划分（细分组优先 ⇒ 找到的就是最细的合法划分） */
    const int32_t maxGroup = (poolCount < kFactorMaxGroupSize) ? poolCount : kFactorMaxGroupSize;
    uint32_t combo[kFactorMaxGroupSize + 1];
    for (int32_t size = 1; size <= maxGroup; ++size) {
        combo[0] = static_cast<uint32_t>(first);
        if (size == 1) {
            if (GroupTrySet(ws, combo, 1, used)) {
                return true;
            }
            if (ws->overflow) {
                return false;
            }
            continue;
        }
        /* 其余候选 = 未用碎片中去掉 `first` 的那些 */
        uint32_t rest[kFactorMaxDeg];
        int32_t restCount = 0;
        for (int32_t i = 0; i < poolCount; ++i) {
            if (pool[i] != static_cast<uint32_t>(first)) {
                rest[restCount] = pool[i];
                ++restCount;
            }
        }
        int32_t pos = 1;
        if (GroupCombos(ws, rest, restCount, size - 1, 0, combo, &pos, used)) {
            return true;
        }
        if (ws->overflow) {
            return false;
        }
    }
    return false;
}

/**
 * 分组：把模 `p` 的碎片分成若干组，每组对应**一个**有理因子
 * @param[in]  p      模数
 * @param[in]  pieces 模 `p` 的碎片（首一、互素）
 * @param[in]  g      原式（首一有理多项式）
 * @param[in]  aBound 分子上界
 * @param[in]  bBound 分母上界
 * @param[out] out    分出的首一有理因子（新建；失败时不写）
 * @note 分组是**必要**的：某个有理因子在模 `p` 下分裂成多片时，**单片**重构取回的是
 *       **伪因子**（有理重构只保证「与该片同余的那个有理数」唯一，**不**保证它是有理因子）。
 *       判据：每组重构的结果必须**整除** `g`，且各组之积必须**精确**等于 `g`。
 * @warning 组合搜索是**指数级**的 ⇒ 预算（`kFactorMaxGroupTries`）耗尽即如实报告
 *          `XM_UNSUPPORTED`（能力边界），**不**返回「猜的」分解。
 */
XmStatus GroupPieces(uint32_t p, const XmI_Buffer<FPoly>& pieces, const XmPolyOpaque* g,
                     const XmBigInt aBound, const XmBigInt bBound, XmI_Buffer<XmPolyOpaque>* out)
{
    if ((pieces.Size() == 0u) || (g == nullptr) || (out == nullptr)) {
        return XM_BAD_PARAM;
    }
    GroupSearch ws;
    ws.p = p;
    ws.pieces = &pieces;
    ws.g = g;
    ws.aBound = aBound;
    ws.bBound = bBound;
    if (!GroupSearchRun(&ws, 0u)) {
        if (ws.overflow) {
            return XM_UNSUPPORTED; /* 组合预算耗尽（能力边界） */
        }
        return XM_NUMERIC; /* 不存在合法划分 ⇒ 内部不自洽 */
    }
    size_t pushed = 0u;
    for (int32_t i = 0; i < ws.factorCount; ++i) {
        XmPolyOpaque copy = {};
        const XmStatus st = XmI_PolyCopy(&ws.factors[i], &copy);
        if (!XM_SUCCEEDED(st)) {
            for (int32_t j = 0; j < ws.factorCount; ++j) {
                XmI_PolyFree(&ws.factors[j]);
            }
            /* ★ 已推入 `out` 的那几份必须释放：`XmI_Buffer` 的析构**只**回收内存块，
               **不**回收元素持有的系数数组 ⇒ 不释放即泄漏（纯释放 ⇒ 不改分配序列）。*/
            for (size_t j = 0; j < pushed; ++j) {
                XmI_PolyFree(&(*out)[j]);
            }
            out->Clear();
            return st;
        }
        const XmStatus pst = out->PushBack(copy);
        if (!XM_SUCCEEDED(pst)) {
            XmI_PolyFree(&copy);
            for (int32_t j = 0; j < ws.factorCount; ++j) {
                XmI_PolyFree(&ws.factors[j]);
            }
            for (size_t j = 0; j < pushed; ++j) {
                XmI_PolyFree(&(*out)[j]);
            }
            out->Clear();
            return pst;
        }
        ++pushed;
        XmI_PolyFree(&ws.factors[i]);
    }
    return XM_OK;
}

/** 一次分解所需的界（首一有理因子的分子/分母上界 + 候选素数序列起点） */
struct FactorBounds {
    XmBigInt aBound = nullptr; ///< 分子绝对值上界（Mignotte 界）
    XmBigInt bBound = nullptr; ///< 分母上界（`lc(ip)`）
    uint64_t start = 0ull;     ///< 候选素数序列的起点（≥ `2·A·B + 1`）
};

/**
 * 计算一次分解所需的界
 * @param[in]  ip  本原整数多项式（`ip` 与 `g` 的**首一**有理因子相同）
 * @param[in]  deg `ip` 的次数
 * @param[out] out 界（成功时 `aBound` / `bBound` 归调用方所有）
 * @note 分子上界 = Mignotte 界 `2^deg · max|A_i| · ceil(sqrt(deg+1))`；
 *       分母上界 = `lc(ip)`（首一有理因子的分母整除 `lc(ip)`）。
 */
XmStatus ComputeBounds(const XmPolyOpaque* ip, int32_t deg, FactorBounds* out)
{
    if ((ip == nullptr) || (out == nullptr)) {
        return XM_BAD_PARAM;
    }
    /* `max|A_i|` */
    XmBigInt maxAbs = nullptr;
    XmStatus st = XmBigInt_FromI64(0, &maxAbs);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    for (int32_t i = 0; i < ip->count; ++i) {
        if (ip->nums[i] == nullptr) {
            continue;
        }
        XmBigInt absVal = nullptr;
        st = XmBigInt_Abs(ip->nums[i], &absVal);
        if (!XM_SUCCEEDED(st)) {
            (void)XmBigInt_Release(maxAbs);
            return st;
        }
        int32_t cmp = 0;
        st = XmBigInt_Cmp(absVal, maxAbs, &cmp);
        if (!XM_SUCCEEDED(st)) {
            (void)XmBigInt_Release(absVal);
            (void)XmBigInt_Release(maxAbs);
            return st;
        }
        if (cmp > 0) {
            /* ⚠ **先复制再释放**：`absVal` 在此处仍归本函数所有 ⇒ 直接拷贝它
               （先释放再拷贝 = use-after-free ⇒ 句柄悬垂 ⇒ 后续大整数乘法读到
               已回收的内存 ⇒ 段错误）。本仓历史上踩过同款缺陷。*/
            XmBigInt bigger = nullptr;
            st = XmBigInt_Copy(absVal, &bigger);
            (void)XmBigInt_Release(absVal);
            if (!XM_SUCCEEDED(st)) {
                (void)XmBigInt_Release(maxAbs);
                return st;
            }
            (void)XmBigInt_Release(maxAbs);
            maxAbs = bigger;
        } else {
            (void)XmBigInt_Release(absVal);
        }
    }
    /* `2^deg` */
    XmBigInt two = nullptr;
    XmBigInt pow2 = nullptr;
    st = XmBigInt_FromI64(2, &two);
    if (!XM_SUCCEEDED(st)) {
        (void)XmBigInt_Release(maxAbs);
        return st;
    }
    st = XmBigInt_Pow(two, static_cast<uint32_t>(deg), &pow2);
    if (!XM_SUCCEEDED(st)) {
        (void)XmBigInt_Release(maxAbs);
        (void)XmBigInt_Release(two);
        return st;
    }
    /* `ceil(sqrt(deg+1))` */
    XmBigInt scaleFactor = nullptr;
    st = XmBigInt_FromI64(static_cast<int64_t>(CeilSqrt(deg + 1)), &scaleFactor);
    if (!XM_SUCCEEDED(st)) {
        (void)XmBigInt_Release(maxAbs);
        (void)XmBigInt_Release(pow2);
        (void)XmBigInt_Release(two);
        return st;
    }
    /* `aBound = 2^deg · maxAbs · ceil(sqrt(deg+1))` */
    XmBigInt aBound = nullptr;
    st = XmBigInt_Mul(pow2, maxAbs, &aBound);
    if (!XM_SUCCEEDED(st)) {
        (void)XmBigInt_Release(maxAbs);
        (void)XmBigInt_Release(pow2);
        (void)XmBigInt_Release(scaleFactor);
        (void)XmBigInt_Release(two);
        return st;
    }
    XmBigInt aBound2 = nullptr;
    st = XmBigInt_Mul(aBound, scaleFactor, &aBound2);
    (void)XmBigInt_Release(aBound);
    (void)XmBigInt_Release(scaleFactor);
    if (!XM_SUCCEEDED(st)) {
        (void)XmBigInt_Release(maxAbs);
        (void)XmBigInt_Release(pow2);
        (void)XmBigInt_Release(two);
        return st;
    }
    aBound = aBound2;
    /* `bBound = lc(ip)`（真因子的首项系数之积整除 `lc(ip)`） */
    XmBigInt bBound = nullptr;
    XmBigInt lcDen = nullptr;
    st = XmI_PolyCoeff(ip, deg, &bBound, &lcDen);
    if (!XM_SUCCEEDED(st)) {
        (void)XmBigInt_Release(maxAbs);
        (void)XmBigInt_Release(pow2);
        (void)XmBigInt_Release(two);
        (void)XmBigInt_Release(aBound);
        return st;
    }
    (void)XmBigInt_Release(lcDen);
    /* 模数下界：`p > 2·A·B`（有理重构的唯一性条件） */
    XmBigInt lower = nullptr;
    st = XmBigInt_Mul(aBound, bBound, &lower);
    if (!XM_SUCCEEDED(st)) {
        (void)XmBigInt_Release(maxAbs);
        (void)XmBigInt_Release(pow2);
        (void)XmBigInt_Release(two);
        (void)XmBigInt_Release(aBound);
        (void)XmBigInt_Release(bBound);
        return st;
    }
    XmBigInt lower2 = nullptr;
    st = XmBigInt_Mul(lower, two, &lower2);
    (void)XmBigInt_Release(lower);
    if (!XM_SUCCEEDED(st)) {
        (void)XmBigInt_Release(maxAbs);
        (void)XmBigInt_Release(pow2);
        (void)XmBigInt_Release(two);
        (void)XmBigInt_Release(aBound);
        (void)XmBigInt_Release(bBound);
        return st;
    }
    (void)XmBigInt_Release(maxAbs);
    (void)XmBigInt_Release(pow2);
    (void)XmBigInt_Release(two);
    /* 候选素数序列的起点（`lower + 1`；下限 3 ⇒ 模数恒为**奇**素数） */
    int64_t low = 0;
    if (!XM_SUCCEEDED(XmBigInt_ToI64(lower2, &low))) {
        /* `lower` 超出 64 位 ⇒ 必然超出 32 位模数边界（能力边界） */
        (void)XmBigInt_Release(aBound);
        (void)XmBigInt_Release(bBound);
        (void)XmBigInt_Release(lower2);
        return XM_UNSUPPORTED;
    }
    uint64_t start = (low < 0) ? 3ull : (static_cast<uint64_t>(low) + 1ull);
    if (start < 3ull) {
        start = 3ull;
    }
    (void)XmBigInt_Release(lower2); /* 模数下界只用来定起点 ⇒ 用完即释放 */
    out->aBound = aBound;
    out->bBound = bBound;
    out->start = start;
    return XM_OK;
}

XmStatus FactorSquareFreeMonic(const XmPolyOpaque* g, XmI_Buffer<XmPolyOpaque>* out)
{
    const int32_t n = XmI_PolyDegree(g);
    if (n <= 0) {
        return XM_OK; /* 常数或零多项式：没有非平凡因子 */
    }
    /* 本原化的前提：`g` 恒**首一** ⇒ `g = A / lc(A)`（见文件头 R2）⇒ 首项系数必须是 1 */
    {
        XmBigInt ln = nullptr;
        XmBigInt ld = nullptr;
        const XmStatus lst = XmI_PolyCoeff(g, n, &ln, &ld);
        if (!XM_SUCCEEDED(lst)) {
            return lst;
        }
        const bool monic = XmI_BigIsOne(ln) && XmI_BigIsOne(ld);
        (void)XmBigInt_Release(ln);
        (void)XmBigInt_Release(ld);
        if (!monic) {
            return XM_NUMERIC; /* 内部不自洽：平方自由分解的各部分本应首一 */
        }
    }
    if (n == 1) {
        XmPolyOpaque single = {};
        XmStatus st = XmI_PolyCopy(g, &single);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        st = out->PushBack(single);
        if (!XM_SUCCEEDED(st)) {
            /* ★ `XmI_Buffer` 不回收元素持有的系数数组 ⇒ 推入失败必须自行释放。*/
            XmI_PolyFree(&single);
            return st;
        }
        return XM_OK;
    }
    if (n > kFactorMaxDeg) {
        return XM_UNSUPPORTED; /* 次数超出模多项式的次数上限（能力边界） */
    }
    /* 清分母 ⇒ 整系数；再取本原部分 ⇒ `ip`（`g = (content/scale)·ip` ⇒ 标量不影响
       **首一**有理因子 ⇒ `ip` 与 `g` 的首一不可约因子相同） */
    XmPolyOpaque ia = {};
    XmBigInt scale = nullptr;
    XmStatus st = XmI_PolyToInteger(g, &ia, &scale);
    (void)XmBigInt_Release(scale);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    XmBigInt content = nullptr;
    st = XmI_PolyContentInt(&ia, &content);
    if (!XM_SUCCEEDED(st)) {
        XmI_PolyFree(&ia);
        return st;
    }
    XmPolyOpaque ip = {};
    st = XmI_PolyPrimitiveInt(&ia, &ip);
    XmI_PolyFree(&ia);
    (void)XmBigInt_Release(content);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    const int32_t deg = XmI_PolyDegree(&ip);
    /* 界：分子上界（Mignotte）/ 分母上界（`lc(ip)`）/ 候选素数序列起点 */
    FactorBounds bounds;
    st = ComputeBounds(&ip, deg, &bounds);
    if (!XM_SUCCEEDED(st)) {
        XmI_PolyFree(&ip);
        return st;
    }
    /* ── 候选素数循环 ────────────────────────────────────────────────────────
       每个候选素数都走完整链路：降幂 → `F_p[x]` 分解 → 有理重构 → **乘积校验**。
       乘积校验是本算法的**正确性闸门**：某个有理因子在模 `p` 下**分裂**（碎成多个
       不可约因子）时，逐片重构取回的是**伪因子** ⇒ 乘积 ≠ 原式 ⇒ 换下一个素数重来
       （确定性素数序列 ⇒ 同一输入必得同一结果）。*/
    uint64_t start = bounds.start;
    for (int32_t attempt = 0; attempt < kFactorMaxPrimeTries; ++attempt) {
        uint64_t cand = 0ull;
        const XmStatus pst = NextCandidatePrime(start, &cand);
        if (!XM_SUCCEEDED(pst)) {
            break; /* 32 位模数边界内已无素数（能力边界） */
        }
        start = cand + 2ull;
        const uint32_t p = static_cast<uint32_t>(cand);
        /* ① 降幂必须**保次数**：`p ∤ lc(ip)`（否则首项系数被 `p` 吃掉） */
        if (!LeadingCoeffSurvives(bounds.bBound, p)) {
            continue;
        }
        /* ② 构造 `ip mod p` 并检查平方自由 */
        FPoly fmod = {};
        st = BuildFpPoly(&ip, p, &fmod);
        if (!XM_SUCCEEDED(st)) {
            (void)XmBigInt_Release(bounds.aBound);
            (void)XmBigInt_Release(bounds.bBound);
            XmI_PolyFree(&ip);
            return st;
        }
        if ((fmod.n != (deg + 1)) || !IsSquarefreeMod(p, fmod)) {
            continue;
        }
        /* ③ 首一化（模 `p` 的因子必须首一 ⇒ 重构结果才是**首一**有理因子） */
        uint32_t inv = 0u;
        if (!XmI_InvMod(fmod.c[deg], p, &inv)) {
            (void)XmBigInt_Release(bounds.aBound);
            (void)XmBigInt_Release(bounds.bBound);
            XmI_PolyFree(&ip);
            return XM_NUMERIC;
        }
        for (int32_t i = 0; i < fmod.n; ++i) {
            fmod.c[i] = XmI_MulMod(fmod.c[i], inv, p);
        }
        /* ④ `F_p[x]` 上的分解 */
        XmI_Buffer<FPoly> pieces;
        st = FpFactorSquarefree(p, fmod, &pieces);
        if (!XM_SUCCEEDED(st)) {
            (void)XmBigInt_Release(bounds.aBound);
            (void)XmBigInt_Release(bounds.bBound);
            XmI_PolyFree(&ip);
            return st;
        }
        if (pieces.Size() == 1u) {
            /* `ip mod p` 不可约 ⇒ `ip` 在 `Z[x]` 上不可约 ⇒ `g` 在 `Q[x]` 上不可约 */
            XmPolyOpaque single = {};
            st = XmI_PolyCopy(g, &single);
            (void)XmBigInt_Release(bounds.aBound);
            (void)XmBigInt_Release(bounds.bBound);
            XmI_PolyFree(&ip);
            if (!XM_SUCCEEDED(st)) {
                return st;
            }
            st = out->PushBack(single);
            if (!XM_SUCCEEDED(st)) {
                /* ★ 同上：推入失败必须自行释放 `single`。*/
                XmI_PolyFree(&single);
                return st;
            }
            return XM_OK;
        }
        /* ⑤ 分组：把碎片分成若干组，每组对应**一个**有理因子
           （有理因子在模 `p` 下分裂时，单片重构取回的是伪因子 ⇒ 必须分组） */
        XmI_Buffer<XmPolyOpaque> groups;
        st = GroupPieces(p, pieces, g, bounds.aBound, bounds.bBound, &groups);
        if (!XM_SUCCEEDED(st)) {
            /* ★ `groups` 里可能已持有因子（`XmI_Buffer` 的析构**不**回收元素持有的
               系数数组）⇒ 换素数重试前必须逐个释放（纯释放 ⇒ 不改分配序列）。*/
            FreeFactorList(&groups);
            if (st == XM_OOM) {
                /* ★ **资源不足不是「本素数不适用」** ⇒ 不得被 `continue` 洗成换素数
                   重试（03 篇 §5「失败码必须按成因可区分」+ §5.1.1：`XM_OOM` = 内存不足、
                   `XM_UNSUPPORTED` = 能力边界 ⇒ 两者对调用方的处置完全不同：前者该加
                   预算或换机器，后者该改参数或换后端）⇒ 内存不足必须**如实上报**，
                   不得被重试掩盖成「这个素数不行」。 */
                (void)XmBigInt_Release(bounds.aBound);
                (void)XmBigInt_Release(bounds.bBound);
                XmI_PolyFree(&ip);
                return st;
            }
            /* 本模数下找不到合法划分（或组合预算耗尽）⇒ 换素数重试 */
            continue;
        }
        if ((groups.Size() == 1u) && (XmI_PolyDegree(&groups.Data()[0]) == deg)) {
            /* 唯一的一组就是原式 ⇒ 原式在 `Q[x]` 上**不可约**（不可再递归，否则自环） */
            st = out->PushBack(groups.Data()[0]);
            if (!XM_SUCCEEDED(st)) {
                /* ★ 推入失败：`groups` 的元素内存必须自行释放（`Clear()` 只回收长度）。*/
                XmI_PolyFree(&groups.Data()[0]);
            }
            groups.Clear(); /* 所有权已移交给 `out` ⇒ 不再释放 */
            (void)XmBigInt_Release(bounds.aBound);
            (void)XmBigInt_Release(bounds.bBound);
            XmI_PolyFree(&ip);
            return st;
        }
        /* ⑥ 逐组递归分解 */
        for (size_t i = 0; i < groups.Size(); ++i) {
            st = FactorSquareFreeMonic(&groups.Data()[i], out);
            if (!XM_SUCCEEDED(st)) {
                FreeFactorList(&groups);
                (void)XmBigInt_Release(bounds.aBound);
                (void)XmBigInt_Release(bounds.bBound);
                XmI_PolyFree(&ip);
                return st;
            }
        }
        FreeFactorList(&groups);
        (void)XmBigInt_Release(bounds.aBound);
        (void)XmBigInt_Release(bounds.bBound);
        XmI_PolyFree(&ip);
        return XM_OK;
    }
    /* 候选素数预算耗尽（能力边界）：如实报告，**不**返回「猜的」分解 */
    (void)XmBigInt_Release(bounds.aBound);
    (void)XmBigInt_Release(bounds.bBound);
    XmI_PolyFree(&ip);
    return XM_UNSUPPORTED;
}

/** 两个因子的比较：次数升序；同次数按系数自低次向高次逐项比较（有理数比较） */
int32_t CompareFactors(const XmPolyOpaque* a, const XmPolyOpaque* b)
{
    const int32_t da = XmI_PolyDegree(a);
    const int32_t db = XmI_PolyDegree(b);
    if (da != db) {
        return (da < db) ? -1 : 1;
    }
    for (int32_t i = 0; i <= da; ++i) {
        XmBigInt an = nullptr;
        XmBigInt ad = nullptr;
        XmBigInt bn = nullptr;
        XmBigInt bd = nullptr;
        if (!XM_SUCCEEDED(XmI_PolyCoeff(a, i, &an, &ad)) ||
            !XM_SUCCEEDED(XmI_PolyCoeff(b, i, &bn, &bd))) {
            (void)XmBigInt_Release(an);
            (void)XmBigInt_Release(ad);
            (void)XmBigInt_Release(bn);
            (void)XmBigInt_Release(bd);
            return 0;
        }
        const int32_t cmp = XmI_RatCmp(an, ad, bn, bd);
        (void)XmBigInt_Release(an);
        (void)XmBigInt_Release(ad);
        (void)XmBigInt_Release(bn);
        (void)XmBigInt_Release(bd);
        if (cmp != 0) {
            return cmp;
        }
    }
    return 0;
}

/** 插入排序（因子个数 ≤ 次数 ⇒ 规模极小；**确定性** ⇒ 顺序稳定可复现） */
void SortFactors(XmI_Buffer<XmPolyOpaque>* list)
{
    for (size_t i = 1; i < list->Size(); ++i) {
        XmPolyOpaque key = list->Data()[i];
        size_t j = i;
        while ((j > 0u) && (CompareFactors(&list->Data()[j - 1u], &key) > 0)) {
            list->Data()[j] = list->Data()[j - 1u];
            --j;
        }
        list->Data()[j] = key;
    }
}

/** 是否为单位元 1（与"零多项式"是两件事） */
bool IsUnitPoly(const XmPolyOpaque* p)
{
    if ((p == nullptr) || (p->count != 1)) {
        return false;
    }
    if (!XmI_BigIsOne(p->dens[0])) {
        return false;
    }
    return XmI_BigIsOne(p->nums[0]);
}

} /* namespace */

XmStatus XmNumberTheory_PolyFactor(const XmPoly a, XmPoly* factors, int32_t cap, int32_t* count,
                                   XmBigInt* leadNum, XmBigInt* leadDen)
{
    if ((a == nullptr) || (count == nullptr) || (leadNum == nullptr) || (leadDen == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (cap < 0) {
        return XM_BAD_PARAM;
    }
    /* 两段式房规：`cap == 0` 是**显式查询模式** ⇒ 缓冲可为 NULL；
       `cap > 0` 时缓冲必须给。*/
    if ((cap > 0) && (factors == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (a->count == 0) {
        /* 零多项式：没有有限分解（每个数都是它的根 ⇒ 无有限因子分解） */
        return XM_DOMAIN;
    }
    const int32_t deg = XmI_PolyDegree(a);
    XmBigInt lcNum = nullptr;
    XmBigInt lcDen = nullptr;
    XmStatus st = XmI_PolyCoeff(a, deg, &lcNum, &lcDen);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    if (deg == 0) {
        /* 常数多项式：分解为空；整体标量就是该常数 */
        XmBigInt num = nullptr;
        XmBigInt den = nullptr;
        st = XmBigInt_Copy(lcNum, &num);
        if (!XM_SUCCEEDED(st)) {
            (void)XmBigInt_Release(lcNum);
            (void)XmBigInt_Release(lcDen);
            return st;
        }
        st = XmBigInt_Copy(lcDen, &den);
        (void)XmBigInt_Release(lcNum);
        (void)XmBigInt_Release(lcDen);
        if (!XM_SUCCEEDED(st)) {
            (void)XmBigInt_Release(num);
            return st;
        }
        *count = 0;
        *leadNum = num;
        *leadDen = den;
        return XM_OK;
    }
    /* 首一化：`mono = a / lc(a)`（首一 ⇒ 因子恒首一 ⇒ 整体标量由 `lead` 承载） */
    XmBigInt monoNum = nullptr;
    XmBigInt monoDen = nullptr;
    st = XmI_PolyCoeff(a, deg, &monoNum, &monoDen);
    if (!XM_SUCCEEDED(st)) {
        (void)XmBigInt_Release(lcNum);
        (void)XmBigInt_Release(lcDen);
        return st;
    }
    XmPolyOpaque mono;
    st = XmI_PolyScale(a, monoDen, monoNum, &mono);
    (void)XmBigInt_Release(monoNum);
    (void)XmBigInt_Release(monoDen);
    if (!XM_SUCCEEDED(st)) {
        (void)XmBigInt_Release(lcNum);
        (void)XmBigInt_Release(lcDen);
        return st;
    }
    /* 第一步：平方自由分解（**复用**已落地的公共入口 ⇒ 不另写一份 Yun） */
    XmPoly monoHandle = nullptr;
    st = XmI_PolyHandleNew(&mono, &monoHandle);
    if (!XM_SUCCEEDED(st)) {
        /* ★ `XmI_PolyHandleNew` **接管** `mono` 的系数数组 ⇒ 失败时数组仍在 `mono` 里
           ⇒ 必须由本处释放（否则首一化工作区泄漏；纯释放 ⇒ 不改分配序列）。*/
        XmI_PolyFree(&mono);
        (void)XmBigInt_Release(lcNum);
        (void)XmBigInt_Release(lcDen);
        return st;
    }
    int32_t partCount = 0;
    st = XmNumberTheory_PolySquareFree(monoHandle, nullptr, 0, &partCount);
    if (!XM_SUCCEEDED(st)) {
        XmI_PolyHandleFree(monoHandle);
        (void)XmBigInt_Release(lcNum);
        (void)XmBigInt_Release(lcDen);
        return st;
    }
    XmI_Buffer<XmPoly> partBuf;
    st = partBuf.Resize(static_cast<size_t>(partCount));
    if (!XM_SUCCEEDED(st)) {
        XmI_PolyHandleFree(monoHandle);
        (void)XmBigInt_Release(lcNum);
        (void)XmBigInt_Release(lcDen);
        return st;
    }
    int32_t gotCount = 0;
    st = XmNumberTheory_PolySquareFree(monoHandle, partBuf.Data(), partCount, &gotCount);
    /* 留一份首一化原式的副本供「因子之积 == 原式」的实现侧自检用 */
    XmPolyOpaque monoCopy = {};
    st = XmI_PolyCopy(monoHandle, &monoCopy);
    XmI_PolyHandleFree(monoHandle);
    if (!XM_SUCCEEDED(st)) {
        for (int32_t i = 0; i < gotCount; ++i) {
            XmI_PolyHandleFree(partBuf[static_cast<size_t>(i)]);
        }
        (void)XmBigInt_Release(lcNum);
        (void)XmBigInt_Release(lcDen);
        return st;
    }
    /* 逐部分分解：第 `i` 部分的重数恰为 `i+1` ⇒ 每个不可约因子列 `i+1` 次 */
    XmI_Buffer<XmPolyOpaque> factorList;
    for (int32_t i = 0; i < gotCount; ++i) {
        XmPolyOpaque* part = partBuf[static_cast<size_t>(i)];
        if (IsUnitPoly(part)) {
            continue; /* 单位部分：没有该重数的因子 */
        }
        if (XmI_PolyDegree(part) == 0) {
            /* 首一多项式的常数部分只能是 1 ⇒ 出现别的常数即内部不自洽 */
            for (int32_t j = 0; j < gotCount; ++j) {
                XmI_PolyHandleFree(partBuf[static_cast<size_t>(j)]);
            }
            FreeFactorList(&factorList);
            XmI_PolyFree(&monoCopy);
            (void)XmBigInt_Release(lcNum);
            (void)XmBigInt_Release(lcDen);
            return XM_NUMERIC;
        }
        XmI_Buffer<XmPolyOpaque> partFactors;
        st = FactorSquareFreeMonic(part, &partFactors);
        if (!XM_SUCCEEDED(st)) {
            /* ★ `FactorSquareFreeMonic` 的契约是「`out` 由**调用方**释放」⇒ **失败时
               `out` 也可能已持有部分因子**（递归分解里：前几个分组已成功推进 `out`，
               后一个分组失败 ⇒ 整条路径返回失败，但已推进的因子**仍然在 `out` 里**）
               ⇒ 本失败出口**必须**逐个释放，否则这些因子（连同其系数数组与
               `XmBigInt` 句柄）**无人回收**（as 实测：OOM 注入路径上每次命中泄漏
               一份一次因子的副本 ⇒ `NumberTheoryPoly` 套件 3840 B / 300 次）。
               纯释放 ⇒ 不改分配序列。 */
            FreeFactorList(&partFactors);
            for (int32_t j = 0; j < gotCount; ++j) {
                XmI_PolyHandleFree(partBuf[static_cast<size_t>(j)]);
            }
            FreeFactorList(&factorList);
            XmI_PolyFree(&monoCopy);
            (void)XmBigInt_Release(lcNum);
            (void)XmBigInt_Release(lcDen);
            return st;
        }
        for (size_t j = 0; j < partFactors.Size(); ++j) {
            for (int32_t rep = 0; rep <= i; ++rep) {
                XmPolyOpaque copy;
                st = XmI_PolyCopy(&partFactors.Data()[j], &copy);
                if (!XM_SUCCEEDED(st)) {
                    FreeFactorList(&partFactors);
                    for (int32_t k = 0; k < gotCount; ++k) {
                        XmI_PolyHandleFree(partBuf[static_cast<size_t>(k)]);
                    }
                    FreeFactorList(&factorList);
                    XmI_PolyFree(&monoCopy);
                    (void)XmBigInt_Release(lcNum);
                    (void)XmBigInt_Release(lcDen);
                    return st;
                }
                st = factorList.PushBack(copy);
                if (!XM_SUCCEEDED(st)) {
                    XmI_PolyFree(&copy);
                    FreeFactorList(&partFactors);
                    for (int32_t k = 0; k < gotCount; ++k) {
                        XmI_PolyHandleFree(partBuf[static_cast<size_t>(k)]);
                    }
                    FreeFactorList(&factorList);
                    XmI_PolyFree(&monoCopy);
                    (void)XmBigInt_Release(lcNum);
                    (void)XmBigInt_Release(lcDen);
                    return st;
                }
            }
        }
        FreeFactorList(&partFactors);
    }
    for (int32_t j = 0; j < gotCount; ++j) {
        XmI_PolyHandleFree(partBuf[static_cast<size_t>(j)]);
    }
    /* 实现侧自检：因子之积必须**精确**等于首一化后的原式（恒等式的复核）
       ⇒ 有理重构一旦取错系数，这里立刻发现（返回 XM_NUMERIC，不写任何出参）。*/
    {
        XmBigInt oneNum = nullptr;
        XmBigInt oneDen = nullptr;
        st = XmBigInt_FromI64(1, &oneNum);
        if (XM_SUCCEEDED(st)) {
            st = XmBigInt_FromI64(1, &oneDen);
        }
        /* ⚠ 局部结构**先零初始化**：失败路径上 `XmI_PolyFree` 读到的是确定的零值
           （而不是未初始化的栈垃圾）——本仓踩过的「use-after-free ⇒ 死循环」同款纪律。*/
        XmPolyOpaque prod = {};
        XmPolyOpaque diff = {};
        if (XM_SUCCEEDED(st)) {
            st = XmI_PolyAlloc(&prod, 1);
        }
        if (XM_SUCCEEDED(st)) {
            st = XmI_PolySetCoeff(&prod, 0, oneNum, oneDen);
            if (XM_SUCCEEDED(st)) {
                /* ⚠ `XmI_PolySetCoeff` **接管**句柄所有权 ⇒ 成功后**不得**再释放
                   （释放即 double free）。*/
                oneNum = nullptr;
                oneDen = nullptr;
            }
        }
        (void)XmBigInt_Release(oneNum);
        (void)XmBigInt_Release(oneDen);
        for (size_t i = 0; XM_SUCCEEDED(st) && (i < factorList.Size()); ++i) {
            XmPolyOpaque next = {};
            st = XmI_PolyMul(&prod, &factorList.Data()[i], &next);
            XmI_PolyFree(&prod);
            if (!XM_SUCCEEDED(st)) {
                break;
            }
            prod = next;
        }
        if (XM_SUCCEEDED(st)) {
            st = XmI_PolySub(&monoCopy, &prod, &diff);
            if (XM_SUCCEEDED(st) && (diff.count != 0)) {
                st = XM_NUMERIC; /* 因子之积 ≠ 首一化原式 ⇒ 内部不一致 */
            }
            XmI_PolyFree(&diff);
        }
        XmI_PolyFree(&prod);
        XmI_PolyFree(&monoCopy);
        if (!XM_SUCCEEDED(st)) {
            FreeFactorList(&factorList);
            (void)XmBigInt_Release(lcNum);
            (void)XmBigInt_Release(lcDen);
            return st;
        }
    }
    SortFactors(&factorList);
    const int32_t need = static_cast<int32_t>(factorList.Size());

    /* ★ 22 篇 §3.1（通用判据，D-105）：失败路径**一律不写任何调用方出参**。
     *   ⇒ 原实现有两处违规：
     *     ① **查询模式**（`cap == 0`）：先写 `*count = need`，**之后**才复制首项
     *        系数（可 `XM_OOM`）⇒ 失败时 `*count` 已被改写；
     *     ② **填充模式**：先把 `factors[i]` 拷进调用方的数组，**之后**才复制首项
     *        系数（可 `XM_OOM`）⇒ 失败时调用方数组里留下**半成品**因子。
     *   ⇒ 正解：**内部工作区算完 → 最后一次性提交**。
     *
     *   ⚠ **容量不足（`XM_OVERFLOW`）的判定必须排在复制之前**：它是 E1 例外
     *     （写需求数），且失败码必须恒为 `XM_OVERFLOW` ⇒ 若把复制提到它前面，
     *     分配失败会把 `XM_OVERFLOW` 顶成 `XM_OOM` ⇒ 调用方拿不到需求数、
     *     两段式退化。故 `cap > 0 && cap < need` 先行短路。 */
    if ((cap > 0) && (cap < need)) {
        /* 容量不足：只写需求数（E1）；`factors` 与 `leadNum` / `leadDen` **不写** */
        *count = need;
        FreeFactorList(&factorList);
        (void)XmBigInt_Release(lcNum);
        (void)XmBigInt_Release(lcDen);
        return XM_OVERFLOW;
    }

    /* 内部工作区：首项系数（分子 / 分母）——此步可能 `XM_OOM` */
    XmBigInt num = nullptr;
    XmBigInt den = nullptr;
    st = XmBigInt_Copy(lcNum, &num);
    if (XM_SUCCEEDED(st)) {
        st = XmBigInt_Copy(lcDen, &den);
    }
    (void)XmBigInt_Release(lcNum);
    (void)XmBigInt_Release(lcDen);
    if (!XM_SUCCEEDED(st)) {
        (void)XmBigInt_Release(num);
        FreeFactorList(&factorList);
        return st; /* 失败：`factors` / `*count` / `*leadNum` / `*leadDen` 一字未动 */
    }

    if (cap == 0) {
        /* 查询模式：写需求数与首项系数；**不写** `factors` */
        *count = need;
        *leadNum = num;
        *leadDen = den;
        FreeFactorList(&factorList);
        return XM_OK;
    }

    /* 全部成功后才写调用方的数组（失败不留半成品） */
    XmI_Buffer<XmPoly> handles;
    st = handles.Resize(static_cast<size_t>(need));
    if (!XM_SUCCEEDED(st)) {
        (void)XmBigInt_Release(num);
        (void)XmBigInt_Release(den);
        FreeFactorList(&factorList);
        return st;
    }
    for (int32_t i = 0; i < need; ++i) {
        XmPoly handle = nullptr;
        st = XmI_PolyHandleNew(&factorList.Data()[static_cast<size_t>(i)], &handle);
        if (!XM_SUCCEEDED(st)) {
            for (int32_t j = 0; j < i; ++j) {
                XmI_PolyHandleFree(handles[static_cast<size_t>(j)]);
            }
            (void)XmBigInt_Release(num);
            (void)XmBigInt_Release(den);
            FreeFactorList(&factorList);
            return st;
        }
        handles[static_cast<size_t>(i)] = handle;
    }
    /* ★ 一次性提交：此后再无任何可能失败的调用 */
    for (int32_t i = 0; i < need; ++i) {
        factors[i] = handles[static_cast<size_t>(i)];
    }
    *count = need;
    *leadNum = num;
    *leadDen = den;
    FreeFactorList(&factorList);
    return XM_OK;
}
