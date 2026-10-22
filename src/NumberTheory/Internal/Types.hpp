/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Types.hpp
 *  模块:   numtheory（L1 数论·多项式·有限域） / internal（内部表示与共享助手）
 *  职责:   本层内部的任意精度整数表示与算术原语、模运算核、素性判据核、
 *          分解核，以及第二条 Bernoulli 计算路径的声明
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 为什么本层需要自己的任意精度整数**：L0-Arith 的 `XmBigInt` 在内置
 *      回退构型下的幅值上限是 **64 位**（`XmBigInt_MaxBits` 恒返回 64），而
 *      Bernoulli 数的**中间量**远超 64 位——例如 B_2m 的分子约 2^41，公共分母
 *      （(2m+1)! 口径）约 2^133，而显式二项式求和路径的中间量约 2^260。
 *      ⇒ 「用 `XmBigInt` 逐步算 B_n」在本构型**必然中途溢出**（返回
 *      `XM_UNSUPPORTED`/`XM_NUMERIC`），不是"慢"，是**算不出来**。
 *      故本层自带一份**内部**任意精度整数（仅本层可见，公共面仍只经
 *      `XmRational` / `XmBigInt` 出入），把精度问题挡在内部边界之内。
 *
 *      **R2 内部表示与公共面严格分离**：公共头里**不出现** `XmIBigInt`（公共
 *      ABI 面不含任何布局，00 篇 §6.2）⇒ 本头是**私有头**，只能被 `src/NumberTheory/`
 *      内部与**白盒测试**引用。
 *
 *      **R3 尾数以「字」规范化**：最高字非零 ⇒「零」有唯一表示（sign=0 且尾数
 *      为空）⇒ 相等判定无需特例分支。规范化在**构造点**与**每次运算返回前**各
 *      执行一次：不变量交给调用方维护等于没有不变量（04 篇 §4.4 纪律 9 同款）。
 *
 *      **R4 幅值上限是显式常量，不是"跑到崩为止"**：尾数长度上限
 *      `kXmIBigIntMaxLimbs` = 2^14 字（32 位/字 ⇒ 幅值上限 2^448），远超本层
 *      任何**已承诺**用途（B_0..B_34 的中间量约 2^260）⇒ 触顶即返回
 *      `XM_UNSUPPORTED`（能力边界），**不是**静默截断。
 *
 *      **R5 共享助手只有一份实现**：凡被两个以上文件用到的助手，一律提到本头并
 *      加 `XmI` 前缀；**禁止**各文件私持一份 `static` 重复实现（两份实现迟早
 *      漂移，而漂移的溢出判定会静默给出错误结果）。
 *
 *      **R6 本层内部大整数是「受登记的过渡态」，不是第三份实现的许可证（D-32）**：
 *      仓库里现有**两份**任意精度整数实现——L0-Arith 的公共 `XmBigInt`（本构型
 *      只承载 64 位幅值）与本头的 `XmIBigInt`（多字，32 位/字）。过渡期**允许**
 *      双实现，但**必须**受登记并有收敛方向：
 *      ① **收敛方向**：把多字能力**下沉**到 L0-Arith 的公共 `XmBigInt`（尾数容量
 *         由固定 64 位扩为可配置），L1 随后**改调 L0 并删除本实现**；
 *      ② **不得再扩公共面**：本层的公共头（`include/XMath/NumberTheory/` 下的
 *         全部头）**不得**出现 `XmIBigInt` 或任何内部表示——公共 ABI 面不含布局
 *         （00 篇 §6.2），公共出入只有 `XmRational` / `XmBigInt` 两个句柄；
 *      ③ **禁止出现第三份实现**：本层**不得**再新增另一套任意精度整数；新的
 *         精确算术需求一律走本实现或 L0 的公共面。
 *      ⇒ 在 L0 公共面接好多字后端之前，**不得**以"顺手"为由把本实现上提到公共
 *      面（那等于把过渡态固化成永久的第二份实现）。
 *
 *      **R7 已知缺口（诚实登记，不自行调和）**：本实现的动态存储走
 *      `std::vector`，分配失败表现为 `std::bad_alloc`（异常）而**不是**
 *      `XM_OOM` ⇒ 公共头登记的 `XM_OOM` 在**内部精确路径**上因此**不可达**；
 *      公共入口里真正能返回 `XM_OOM` 的是 L0-Arith 侧（`XmMem_Alloc` 路径）。
 *      该缺口随 R6 的收敛（下沉到 L0）自动消失：在 L0 侧，分配失败由
 *      `XmMem_Alloc` 统一翻译成 `XM_OOM`。
 *------------------------------------------------------------------------------
 *  依赖:   core/status
 *  导出:   xm::numtheory 命名空间内的 XmIBigInt 与 XmI_* 助手
 *  不变量: XmIBigInt 满足 sign==0 ⇒ 尾数为空、尾数非空 ⇒ 最高字非零；
 *          失败路径不改写任何出参；尾数长度恒不超过 kXmIBigIntMaxLimbs
 *  线程:   immutable（无全局可变状态；值由调用方独占）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（L1 数论第一批切片：内部精确算术与数论核）
 *============================================================================*/
#ifndef XMATH_NUMBERTHEORY_INTERNAL_TYPES_H
#define XMATH_NUMBERTHEORY_INTERNAL_TYPES_H

#include <cstdint>
#include <vector>

#include "XMath/Core/Status.h"

namespace xm {
namespace numtheory {

/// 尾数长度硬上限（32 位字）：2^14 字 ⇒ 幅值上限 2^448 位
/// @note 这是**内部实现**的容量上限（过渡态，见盒式头 R6）；**公共面**真正
///       暴露给调用方的幅值上限要**小得多**——由 L0-Arith 的 `XmBigInt_MaxBits`
///       决定（本构型为 64 位），Bernoulli 精确入口再受「约分后分子/分母装得进
///       64 位」约束 ⇒ 公共可见的连续前缀止于 `B_35`。
constexpr int32_t kXmIBigIntMaxLimbs = 1 << 14;

/// 内部任意精度有符号整数：符号 + 幅值（32 位字，小端序）
struct XmIBigInt {
    int32_t sign = 0;          ///< -1 / 0 / +1；0 表示数值为零（此时尾数为空）
    std::vector<uint32_t> mag; ///< 幅值，小端（最低字在前）；规范化后最高字非零
};

/* ── 任意精度整数原语 ─────────────────────────────────────────────────────── */

/// 规范化：去掉高位零字；零的统一表示为 sign=0 且尾数为空
void XmI_BigNormalize(XmIBigInt* v);

/// 由 64 位有符号整数构造
XmStatus XmI_BigFromI64(int64_t v, XmIBigInt* out);

/// 由 64 位无符号整数构造
XmStatus XmI_BigFromU64(uint64_t v, XmIBigInt* out);

/// 由十进制数字串构造（只接受 '0'..'9'，不接受符号；**空串 ⇒ XM_BAD_PARAM**）
XmStatus XmI_BigFromDecimal(const char* s, XmIBigInt* out);

/// 比较：-1（a < b）/ 0（a == b）/ +1（a > b）
int32_t XmI_BigCmp(const XmIBigInt& a, const XmIBigInt& b);

/// 加法（精确）
XmStatus XmI_BigAdd(const XmIBigInt& a, const XmIBigInt& b, XmIBigInt* out);

/// 减法（精确）
XmStatus XmI_BigSub(const XmIBigInt& a, const XmIBigInt& b, XmIBigInt* out);

/// 乘法（精确；朴素 O(n·m)，无 Karatsuba）
XmStatus XmI_BigMul(const XmIBigInt& a, const XmIBigInt& b, XmIBigInt* out);

/// 整除取余（**向零截断**）；除数为零 ⇒ XM_DOMAIN
XmStatus XmI_BigDivMod(const XmIBigInt& a, const XmIBigInt& b, XmIBigInt* q, XmIBigInt* r);

/// 最大公约数（恒非负；a=b=0 ⇒ 0）
XmStatus XmI_BigGcd(const XmIBigInt& a, const XmIBigInt& b, XmIBigInt* out);

/// 非负整数幂（0 次幂 ⇒ 1，含 0^0 = 1 的约定）
XmStatus XmI_BigPow(const XmIBigInt& base, uint32_t exp, XmIBigInt* out);

/// 二进制位长（幅值的最高非零位下标 + 1）；零 ⇒ 0
int32_t XmI_BigBitLength(const XmIBigInt& v);

/// 转 64 位有符号整数（幅值超出 int64 范围 ⇒ XM_NUMERIC）
XmStatus XmI_BigToI64(const XmIBigInt& v, int64_t* out);

/// 左移（等价于乘 2^bits；**非负**输入）
XmStatus XmI_BigShl(const XmIBigInt& v, uint32_t bits, XmIBigInt* out);

/// 右移（等价于除 2^bits，**向零取整**；**非负**输入）
XmStatus XmI_BigShr(const XmIBigInt& v, uint32_t bits, XmIBigInt* out);

/// 是否为偶数（零视为偶数）
bool XmI_BigIsEven(const XmIBigInt& v);

/// 是否为零
bool XmI_BigIsZero(const XmIBigInt& v);

/// 内部算术基元的**自校验**（恒等式族；返回失败的恒等式条数，0 ⇒ 全过）
/// @note 这是本层「参照侧自检可失败」的落点（A-043 教训）：共享基底一旦出错，
///       两条 Bernoulli 路径会**同时**错 ⇒ 互校将失去意义 ⇒ 基元必须有独立自检。
int32_t XmI_BigSelfCheck(void);

/* ── 模运算核 ────────────────────────────────────────────────────────────── */

/// 模乘：out = (a · b) mod m（要求 a, b ≥ 0 且 m > 0）
XmStatus XmI_BigModMul(const XmIBigInt& a, const XmIBigInt& b, const XmIBigInt& m, XmIBigInt* out);

/// 模幂：out = base^exp mod m（要求 base ≥ 0、exp ≥ 0 且 m > 0）
XmStatus XmI_BigModPow(const XmIBigInt& base, const XmIBigInt& exp, const XmIBigInt& m,
                        XmIBigInt* out);

/// Jacobi 符号 (a/n)（n 须为**奇正**整数；否则返回 0）
int32_t XmI_BigJacobi(const XmIBigInt& a, const XmIBigInt& n);

/* ── 素性判据核 ──────────────────────────────────────────────────────────── */

/// 单底数强 Miller–Rabin 的结果
enum XmIMrOutcome {
    kXmIMrFail = 0,  ///< 该底数给出见证 ⇒ n **必为合数**（确定性结论）
    kXmIMrPass = 1,  ///< 该底数未给出见证
    kXmIMrSkip = -1  ///< 该底数不适用（如 n 整除 a）⇒ 跳过
};

/// 单底数强 Miller–Rabin（n 为奇数 > 2；n-1 = d·2^s，d 奇）
XmStatus XmI_MillerRabinBase(const XmIBigInt& n, const XmIBigInt& d, int32_t s,
                              const XmIBigInt& a, int32_t* outcome);

/// Lucas 判据：取 D 使 Jacobi(D,n) = -1（P=1、Q=(1-D)/4），判 `U_{n+1} ≡ 0 (mod n)`
/// @note 返回 true 表示"通过 Lucas 判据"（probable prime），false 表示**不通过**
///       （⇒ n 必为合数，是确定性结论）。
bool XmI_LucasTest(const XmIBigInt& n);

/// 确定性 Miller–Rabin（12 底数集）在阈值内是否给出证明性结论
/// @param[out] is_prime 结论（0/1）
/// @return XM_OK 表示判定完成。
XmStatus XmI_IsPrimeDeterministic(const XmIBigInt& n, int32_t* is_prime);

/// BPSW 路径：强 Miller–Rabin（底数 2）+ Lucas 判据
/// @param[out] is_prime 结论（0/1；1 表示 probable prime）
/// @return XM_OK 表示判定完成。
XmStatus XmI_IsPrimeProbable(const XmIBigInt& n, int32_t* is_prime);

/* ── 分解核（幅值 ≤ 64 位；05 篇 §4.5「整数分解（>64 位）不支持」）────────── */

/// 确定性伪随机数发生器（SplitMix64）的状态推进；**种子由调用方给出** ⇒ 同一
/// n 的 Pollard rho 轨迹**逐次可复现**（03 篇 §6 的可复现承诺）
uint64_t XmI_SplitMix64(uint64_t* state);

/// 模乘（uint64）：(a · b) mod m（要求 m > 0）
uint64_t XmI_MulModU64(uint64_t a, uint64_t b, uint64_t m);

/// 最大公约数（uint64，二进制 gcd）
uint64_t XmI_GcdU64(uint64_t a, uint64_t b);

/// Pollard rho（Brent 变体 + 批量 gcd，uint64）；找到因子写入 `out` 并返回 true
/// @param[in] max_iter 迭代预算上限（超限 ⇒ 返回 false，调用方据此报
///            `XM_CONVERGENCE`；**绝不**把它当成"是素数"）
bool XmI_PollardRhoU64(uint64_t n, uint64_t seed, uint64_t max_iter, uint64_t* out);

/// 小素数试除（uint64）：把 n 里所有 ≤ limit 的小素因子除掉并写入 `factors`
/// @param[in,out] n  被除数（函数内被修改为**剩余部分**）
/// @return 被除掉的因子个数。
uint32_t XmI_TrialDivideSmallU64(uint64_t* n, uint32_t limit, std::vector<uint64_t>* factors);

/* ── Bernoulli 的第二条独立路径（供白盒交叉校验）──────────────────────────── */

/// Bernoulli 数 B_n 的**主路径**（精确有理，已约分、分母为正）
/// @note 机制：生成函数恒等式 `Σ_{k=0}^{n} C(n+1,k) B_k = 0`（n >= 1）导出的递推
///       `B_n = -(1/(n+1)) Σ_{k=0}^{n-1} C(n+1,k) B_k`；全程**精确整数/有理**，
///       无任何舍入。公共分母口径为 `(n+1)!`（未约分），返回值已约分。
/// @note B_1 = -1/2（第一约定）；B_{2k+1} = 0（k >= 1）。
XmStatus XmI_BernoulliExact(int32_t n, XmIBigInt* num, XmIBigInt* den);

/// 本构型下**可精确表示**的最大 Bernoulli 下标（**连续前缀**口径）
/// @note 口径：从 n = 0 起逐个检查 B_n 的**约分后**分子/分母能否装进 64 位，
///       第一个装不下的下标之前的那一个即为上界（"承诺 B_0..B_max 全部可表示"）。
/// @note 实现是**单趟递推**（不是对每个 n 各算一遍）⇒ 代价 O(max²) 次大整数运算。
int32_t XmI_BernoulliMaxFittingIndex(void);

/// Bernoulli 数的**第二条独立路径**：Entringer 三角给出切线数 T_{2m-1}，再由
/// 恒等式 `B_{2m} = (-1)^{m-1}·2m·T_{2m-1} / (2^{2m}·(2^{2m}-1))` 还原。
/// @note 该路径与主路径在**算法结构上完全不同**（组合三角形 + 切线数关系 vs
///       二项式递推），用于交叉校验主路径。
/// @note B_0 = 1、B_1 = -1/2、B_{2k+1} = 0（k >= 1）按第一约定单独给出。
XmStatus XmI_BernoulliViaTangent(int32_t n, XmIBigInt* num, XmIBigInt* den);

} /* namespace numtheory */
} /* namespace xm */

#endif /* XMATH_NUMBERTHEORY_INTERNAL_TYPES_H */
