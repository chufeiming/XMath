/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Field.h
 *  模块:   numtheory（L1 数论·多项式·有限域） / field（有限域、模逆、受限离散对数）
 *  职责:   `F_p` 与 `F_{p^k}` 的算术、模逆、幂、受限离散对数，以及 `F_p[x]` 的
 *          多项式算术与不可约性判定
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 离散对数是「受限实现」，边界写死在头里**：28 篇 Q-06 裁定「只提供
 *      `F_p` 上的**受限**实现：**BSGS（Baby-Step Giant-Step）+ 阶上界 2²⁰ 的硬界**
 *      （预算可预估，超界返回 `XM_CONVERGENCE`），并在头注释写明**不适用于大域**」。
 *      本头逐字落实这三条：① 算法是 BSGS（**不是** Pollard rho —— 后者的耗时
 *      不可预估，给不出硬上界）；② 子群阶**必须 ≤ 2²⁰**，超界返回
 *      `XM_CONVERGENCE`（**预算耗尽**，与「能力缺失」的 `XM_UNSUPPORTED` 必须可
 *      区分，05 篇 §5 的三分法）；③ 头注释写明**不适用于大域、不得用于密码学**。
 *
 *      **R2 多解语义必须写明**：BSGS 在阶为 `N` 的循环群里解 `g^x = a`，若 `a` 在
 *      `<g>` 中，则解在模 `N` 意义下唯一、在模 `ord(g)` 意义下有 `N/ord(g)` 个。
 *      本接口返回**最小非负解**（在 `0 ≤ x < N` 中取最小者），并**在返回前独立
 *      验证** `g^x = a`（05 篇 §6 锚点 24：「不得返回未经验证的解」）。
 *
 *      **R3 域上下文用「调用方自持的模多项式」而不是库内句柄**：扩域 `F_{p^k}` 的
 *      定义数据只有「特征素数 p + 扩次数 k + 一个首一不可约多项式」⇒ 把它们放进
 *      一个 POD 上下文（调用方自持不可约多项式的缓冲）比让库分配并持有更简单，也
 *      免掉「谁释放不可约多项式」的所有权歧义。上下文带 `structSize` 版本字段
 *      （23 篇 §4 纪律 4）⇒ 将来加字段不破坏已编译的调用方。
 *
 *      **R4 `F_p[x]` 的多项式接口用「视图 + 两段式缓冲」**：域上多项式的系数是
 *      `uint32` 残类，数组长度 = 次数 + 1 ⇒ 用调用方提供的数组（视图）+ 调用方
 *      提供的输出缓冲（两段式）既零分配、又不产生所有权歧义 ⇒ 与 L0 的
 *      `XmBigInt_ToStr` 房规一致（`cap == 0` 是**查询**而不是失败）。
 *------------------------------------------------------------------------------
 *  依赖:   core/status、core/precision
 *  导出:   XmFieldCtx、XmFPolyView、XmFPolyBuf、XmDlogArgs、XM_FIELD_DLOG_MAX_ORDER、
 *          XmNumberTheory_FieldNewFpk、XmNumberTheory_FieldAdd、
 *          XmNumberTheory_FieldSub、XmNumberTheory_FieldMul、
 *          XmNumberTheory_FieldInv、XmNumberTheory_FieldPow、
 *          XmNumberTheory_FieldFermatPow、XmNumberTheory_FieldDiscreteLog、
 *          XmNumberTheory_FieldPolyAdd、XmNumberTheory_FieldPolySub、
 *          XmNumberTheory_FieldPolyMul、XmNumberTheory_FieldPolyDivMod、
 *          XmNumberTheory_FieldPolyGcd、XmNumberTheory_FieldPolyEval、
 *          XmNumberTheory_FieldPolyIsIrreducible
 *  不变量: 域元素恒落在 `[0, p)`；GCD 结果首一；离散对数解恒经独立验证；
 *          失败路径不改写任何出参（`XM_OVERFLOW` 除外，它写需求数）
 *  线程:   immutable（无全局可变状态；上下文与缓冲由调用方独占）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-23  rev1  初版（R7-WA：L1 数论第二批切片 —— 多项式与有限域）
 *      2026-10-24  rev2  补登记 `@retval XM_UNSUPPORTED`（26 篇 A-144 反向判据）：6 个域
 *                     算术入口补上「扩次数 `k > 64`」的触发条件；并订正 `FieldNewFpk` 既有
 *                     一条 `@retval` 的触发条件（原措辞写 p 的幅值，实现实际按扩次数判定）
 *      2026-11-15  rev3  **@retval 对账**（W-R12-RVF-NT：retvallist rev5 修好成员调用
 *                     解析后，长期盲区露出的本头 8 条）：补登记 5 条（`FieldDiscreteLog`
 *                     的 `XM_UNSUPPORTED`；`FieldPolyDivMod` / `FieldPolyIsIrreducible` 的
 *                     `XM_NUMERIC`；`FieldPolyGcd` / `FieldPolyIsIrreducible` 的
 *                     `XM_INVALID_STATE`），并订正 2 条 `XM_BAD_PARAM` 的触发条件
 *                     （`structSize` 不匹配**不是** `XM_BAD_PARAM`，而是**版本不匹配** ⇒
 *                     `XM_INVALID_STATE`，05 篇 §5 契约口径）。**只改注释** ⇒ 公共面
 *                     签名 / 枚举值 / 结构体字段一字未动 ⇒ ABI 零漂移。
 *============================================================================*/
#ifndef XMATH_NUMBERTHEORY_FIELD_H
#define XMATH_NUMBERTHEORY_FIELD_H

#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"

#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/// 受限离散对数的**子群阶硬上界**（2²⁰）[STABLE]
/// @note 依据：28 篇 Q-06（BSGS + 阶上界 2²⁰ 的硬界，超界返回 `XM_CONVERGENCE`）。
/// @note 该上界使 BSGS 的预计算表规模恒 ≤ 2¹⁰ 项（`F_p` 上约 4 KB）⇒ 时间与
///       内存都有**硬上界**，不构成资源耗尽面。
/// @note **不适用于大域**：阶超过该上界的离散对数**不做**（返回
///       `XM_CONVERGENCE`），也不提供 Pollard rho / index calculus 级实现。
#define XM_FIELD_DLOG_MAX_ORDER 1048576u

/// 有限域上下文（`F_p` 与 `F_{p^k}` 统一）[STABLE]
/// @note `k == 1` 表示素域 `F_p`（此时 `modPoly == NULL`、`modPolyLen == 0`）；
///       `k > 1` 表示扩域 `F_{p^k} ≅ F_p[x]/(f)`，`f` 由 `modPoly` 给出。
/// @note **不可约多项式的缓冲由调用方持有**：本结构**不复制**也不释放它 ⇒ 调用方
///       必须保证该缓冲在上下文的使用期内有效。
typedef struct XmFieldCtx {
    int32_t structSize;      ///< 版本化字段：调用方填 `sizeof(XmFieldCtx)`
    uint32_t p;              ///< 特征素数 p（**必须是素数**）
    uint32_t k;              ///< 扩次数 k（k == 1 ⇒ `F_p`；k > 1 ⇒ `F_{p^k}`）
    uint32_t modPolyLen;     ///< 不可约多项式的系数个数（k == 1 ⇒ 0；k > 1 ⇒ k + 1）
    const uint32_t* modPoly; ///< 不可约多项式系数（**低次在前**；k == 1 ⇒ NULL）
    int32_t reserved[3];     ///< 布局稳定（**调用方必须置 0**；不得依赖其内容）
} XmFieldCtx;

/// `F_p[x]` 多项式视图（**不拥有**系数数组）[STABLE]
/// @note 系数**低次在前**；`count == 0` 表示零多项式；每项须落在 `[0, p)`。
typedef struct XmFPolyView {
    int32_t structSize;   ///< 版本化字段：调用方填 `sizeof(XmFPolyView)`
    uint32_t p;           ///< 特征素数 p
    int32_t count;        ///< 系数个数（低次在前）；0 ⇒ 零多项式
    const uint32_t* coeffs; ///< 系数数组（长度 = count）
    int32_t reserved[2];  ///< 布局稳定（**调用方必须置 0**；不得依赖其内容）
} XmFPolyView;

/// `F_p[x]` 多项式的输出缓冲（**两段式**：容量查询 + 填充）[STABLE]
/// @note `cap == 0` 是**查询模式**（不是失败）：写入所需系数个数并返回 XM_OK。
/// @note 容量不足 ⇒ 返回 `XM_OVERFLOW` 并写入需求数，**不写** `data`。
typedef struct XmFPolyBuf {
    int32_t structSize;  ///< 版本化字段：调用方填 `sizeof(XmFPolyBuf)`
    uint32_t* data;      ///< 系数缓冲（**调用方提供**；查询模式可为 NULL）
    int32_t cap;         ///< 缓冲容量（系数个数）
    int32_t count;       ///< 实际写入的系数个数（查询模式写需求数）
    int32_t reserved[2]; ///< 布局稳定（**调用方必须置 0**；不得依赖其内容）
} XmFPolyBuf;

/// 受限离散对数的参数包 [STABLE]
/// @note 把「生成元 / 目标 / 子群阶」打包成一个**版本化**结构 ⇒ 入口的参数个数
///       保持在 5 个以内（22 篇 §3 的参数上限），且将来加字段不破坏 ABI。
typedef struct XmDlogArgs {
    int32_t structSize;  ///< 版本化字段：调用方填 `sizeof(XmDlogArgs)`
    uint32_t order;      ///< 子群阶 N（**必须 ≤ `XM_FIELD_DLOG_MAX_ORDER`**）
    const uint32_t* g;   ///< 生成元（k 个系数，低次在前）
    const uint32_t* a;   ///< 目标元（k 个系数，低次在前）
    int32_t reserved[2]; ///< 布局稳定（**调用方必须置 0**；不得依赖其内容）
} XmDlogArgs;

/**
 * @brief 建立有限域上下文（`F_p` 或 `F_{p^k}`）。[STABLE]
 * @param[in]  p       特征素数（**必须是素数**；`p < 2` 非法）。
 * @param[in]  k       扩次数（`k == 1` ⇒ `F_p`；`k > 1` ⇒ `F_{p^k}`）。
 * @param[in]  modpoly 不可约多项式系数（**低次在前**；长度 = k + 1；`k == 1` 时
 *                      **必须为 NULL**）。
 * @param[out] ctx     域上下文（失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM ctx 为空，或（k == 1 时）modpoly 非空，或（k > 1 时）
 *                   modpoly 为空。
 * @retval XM_DOMAIN    p < 2，或 k == 0，或不可约多项式非法（长度不符、非首一、
 *                   不可约）。
 * @retval XM_UNSUPPORTED 扩次数 `k` 超出本构型的定长缓冲容量边界（`k > 64`）。
 * @retval XM_OOM       内存分配失败。
 * @note **不可约性由本层验证**（失败返回 `XM_DOMAIN`）；本层**不承诺**提供通用的
 *       不可约性**证明**（05 篇 §5 的登记义务）。
 * @note 上下文**不复制**不可约多项式 ⇒ 调用方必须保证 `modpoly` 缓冲在上下文的
 *       使用期内有效。
 * @see XmNumberTheory_FieldMul(), XmNumberTheory_FieldPolyIsIrreducible()
 */
XmStatus XmNumberTheory_FieldNewFpk(uint32_t p, uint32_t k, const uint32_t* modpoly,
                                     XmFieldCtx* ctx);

/**
 * @brief 域元素加法。[STABLE]
 * @param[in]  ctx 域上下文（须由 `XmNumberTheory_FieldNewFpk` 建立）。
 * @param[in]  a   左操作数（k 个系数，低次在前；每项 ∈ `[0, p)`）。
 * @param[in]  b   右操作数（k 个系数，低次在前；每项 ∈ `[0, p)`）。
 * @param[out] out 结果（k 个系数；低次在前；每项 ∈ `[0, p)`）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM ctx / a / b / out 为空。
 * @retval XM_INVALID_STATE ctx 未初始化（`structSize` 不匹配）。
 * @retval XM_DOMAIN    输入元素越界（某项 ≥ p）。
 * @retval XM_UNSUPPORTED 域上下文的扩次数 `k` 超出本构型的定长缓冲容量边界（`k > 64`）。
 * @note 扩域（k > 1）时为**逐系数**相加并模 p（基域 `F_p` 上的加法）。
 * @see XmNumberTheory_FieldMul()
 */
XmStatus XmNumberTheory_FieldAdd(const XmFieldCtx* ctx, const uint32_t* a, const uint32_t* b,
                                  uint32_t* out);

/**
 * @brief 域元素减法。[STABLE]
 * @param[in]  ctx 域上下文（须由 `XmNumberTheory_FieldNewFpk` 建立）。
 * @param[in]  a   被减数（k 个系数，低次在前；每项 ∈ `[0, p)`）。
 * @param[in]  b   减数（k 个系数，低次在前；每项 ∈ `[0, p)`）。
 * @param[out] out 结果（k 个系数；低次在前；每项 ∈ `[0, p)`）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM ctx / a / b / out 为空。
 * @retval XM_INVALID_STATE ctx 未初始化（`structSize` 不匹配）。
 * @retval XM_DOMAIN    输入元素越界（某项 ≥ p）。
 * @retval XM_UNSUPPORTED 域上下文的扩次数 `k` 超出本构型的定长缓冲容量边界（`k > 64`）。
 * @see XmNumberTheory_FieldAdd()
 */
XmStatus XmNumberTheory_FieldSub(const XmFieldCtx* ctx, const uint32_t* a, const uint32_t* b,
                                  uint32_t* out);

/**
 * @brief 域元素乘法。[STABLE]
 * @param[in]  ctx 域上下文（须由 `XmNumberTheory_FieldNewFpk` 建立）。
 * @param[in]  a   左操作数（k 个系数，低次在前；每项 ∈ `[0, p)`）。
 * @param[in]  b   右操作数（k 个系数，低次在前；每项 ∈ `[0, p)`）。
 * @param[out] out 结果（k 个系数；低次在前；每项 ∈ `[0, p)`）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM ctx / a / b / out 为空。
 * @retval XM_INVALID_STATE ctx 未初始化（`structSize` 不匹配）。
 * @retval XM_DOMAIN    输入元素越界（某项 ≥ p）。
 * @retval XM_UNSUPPORTED 域上下文的扩次数 `k` 超出本构型的定长缓冲容量边界（`k > 64`）。
 * @note 扩域（k > 1）时为**模不可约多项式的多项式乘法**（卷积 + 长除法归约）。
 * @note 模乘在任何输入下**不得溢出**：素域路径用 64 位中间量，扩域路径逐项模 p
 *       累加（05 篇 §4.3 纪律 12 的「模乘在任何输入下都不得产生溢出」）。
 * @see XmNumberTheory_FieldAdd(), XmNumberTheory_FieldPow()
 */
XmStatus XmNumberTheory_FieldMul(const XmFieldCtx* ctx, const uint32_t* a, const uint32_t* b,
                                  uint32_t* out);

/**
 * @brief 域元素的逆元。[STABLE]
 * @param[in]  ctx 域上下文（须由 `XmNumberTheory_FieldNewFpk` 建立）。
 * @param[in]  a   待求逆的元素（k 个系数，低次在前；每项 ∈ `[0, p)`）。
 * @param[out] out 逆元（k 个系数；低次在前；每项 ∈ `[0, p)`）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM ctx / a / out 为空。
 * @retval XM_INVALID_STATE ctx 未初始化（`structSize` 不匹配）。
 * @retval XM_DOMAIN    输入元素越界（某项 ≥ p），或元素为零（**零无逆**）。
 * @retval XM_UNSUPPORTED 域上下文的扩次数 `k` 超出本构型的定长缓冲容量边界（`k > 64`）。
 * @note **本入口零分配**（逆元直接写调用方提供的 `out` 缓冲；扩域路径用定长栈上
 *       缓冲）⇒ **没有 `XM_OOM` 路径**。这是**实现形态的事实陈述**，不是对未来的
 *       承诺：调用方无需为「分配失败」准备任何清理逻辑（D-63 ③「预留码写成承诺」
 *       的反面 ⇒ 此处撤回一条无背书的 `XM_OOM`，而不是留着一条永不触发的分支）。
 * @note **统一用扩展欧几里得**（05 篇 §4.3 纪律 13）：费马小定理要 `p-2` 次模幂，
 *       比 `O(log p)` 的 egcd 慢得多，且只对素域成立 ⇒ 扩域也走同一条路。
 * @note 结果满足 `a · a⁻¹ = 1` ⇒ 调用方可独立复算。
 * @see XmNumberTheory_FieldFermatPow()
 */
XmStatus XmNumberTheory_FieldInv(const XmFieldCtx* ctx, const uint32_t* a, uint32_t* out);

/**
 * @brief 域元素的幂（快速幂）。[STABLE]
 * @param[in]  ctx 域上下文（须由 `XmNumberTheory_FieldNewFpk` 建立）。
 * @param[in]  a   底数（k 个系数，低次在前；每项 ∈ `[0, p)`）。
 * @param[in]  exp 指数（**非负**）。
 * @param[out] out 结果（k 个系数；低次在前；每项 ∈ `[0, p)`）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM ctx / a / out 为空。
 * @retval XM_INVALID_STATE ctx 未初始化（`structSize` 不匹配）。
 * @retval XM_DOMAIN    输入元素越界（某项 ≥ p）。
 * @retval XM_UNSUPPORTED 域上下文的扩次数 `k` 超出本构型的定长缓冲容量边界（`k > 64`）。
 * @note 指数 0 ⇒ 单位元 1（含 `0^0 = 1` 的约定）。
 * @note 平方-乘法 ⇒ 代价 `O(log exp)` 次乘法。
 * @see XmNumberTheory_FieldMul(), XmNumberTheory_FieldFermatPow()
 */
XmStatus XmNumberTheory_FieldPow(const XmFieldCtx* ctx, const uint32_t* a, uint32_t exp,
                                  uint32_t* out);

/**
 * @brief 费马幂：`a^(p-2) mod p`（素域内的逆元）。[STABLE]
 * @param[in]  ctx 域上下文（须由 `XmNumberTheory_FieldNewFpk` 建立）。
 * @param[in]  a   底数（**素域元素**：单个系数，∈ `[0, p)`）。
 * @param[out] out 结果（单个系数；∈ `[0, p)`）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM ctx / a / out 为空。
 * @retval XM_INVALID_STATE ctx 未初始化（`structSize` 不匹配），或 `k > 1`。
 * @retval XM_DOMAIN    输入元素越界（a ≥ p）。
 * @retval XM_UNSUPPORTED 域上下文的扩次数 `k` 超出本构型的定长缓冲容量边界（`k > 64`）。
 * @note **只在素域成立**（费马小定理）；扩域（k > 1）返回
 *       `XM_INVALID_STATE`（能力边界，不是"算错了"）。
 * @note 本接口**不是**逆元的推荐路径（推荐 `XmNumberTheory_FieldInv` 的 egcd）：
 *       费马幂要 `p-2` 次模幂，比 egcd 慢得多；保留它是因为它是**独立算法路径**
 *       ⇒ 可用来与 egcd 互校（05 篇 §4.3 纪律 13 的同款手法）。
 * @see XmNumberTheory_FieldInv()
 */
XmStatus XmNumberTheory_FieldFermatPow(const XmFieldCtx* ctx, const uint32_t* a, uint32_t* out);

/**
 * @brief 受限离散对数（BSGS，**阶上界 2²⁰**）。[STABLE]
 * @param[in]  ctx  域上下文（须由 `XmNumberTheory_FieldNewFpk` 建立）。
 * @param[in]  args 参数包（生成元 / 目标 / 子群阶 N）。
 * @param[out] x    解（**标量指数**，最小非负解；`0 ≤ x < order`；**失败时不写**）。
 * @param[out] cert 解的可判定性（**失败时不写**）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM ctx / args / x / cert 为空，或 args 的元素数组为空。
 * @retval XM_INVALID_STATE ctx 未初始化（`structSize` 不匹配）。
 * @retval XM_DOMAIN    输入元素越界（某项 ≥ p），或 `order == 0`（阶未知 ⇒ 预算
 *                      无法界定 ⇒ 输入非法）。
 * @retval XM_CONVERGENCE 子群阶超过 `XM_FIELD_DLOG_MAX_ORDER`（**预算耗尽**，
 *                      与「能力缺失」的 `XM_UNSUPPORTED` 可区分），或在给定阶界内
 *                      **无解**（`a` 不在 `<g>` 生成的子群里）。
 * @retval XM_UNSUPPORTED 域上下文的扩次数 `k` 超出本构型的定长缓冲容量边界（`k > 64`）
 *                      —— 与本族其余入口**同一条**校验（域上下文的扩次数上界；
 *                      ★ **公共头不得出现内部符号名** ⇒ 这里只写校验口径，不写内部函数名）。
 * @retval XM_OOM        内存分配失败。
 * @note **受限实现，不得用于密码学**：算法是 BSGS（Baby-Step Giant-Step），工作量
 *       由 `O(√N)` 界定 ⇒ **可预算**；本库**不实现** Pollard rho / index calculus
 *       级的通用离散对数（05 篇 §4.3 纪律 14 / 28 篇 Q-06）。
 * @note **不适用于大域**：子群阶超过 2²⁰ 一律返回 `XM_CONVERGENCE` ⇒ 大域上的
 *       离散对数是**显式的能力缺口**，正确路径是使用专门的密码学库。
 * @note **多解语义**：返回 `0 ≤ x < order` 中的**最小非负解**；若 `a` 不在 `<g>`
 *       中则**无解**（返回 `XM_CONVERGENCE`）。
 * @note 返回的解**恒经独立验证**（`g^x = a` 逐位复算）⇒ 不会出现未经验证的解
 *       （05 篇 §6 锚点 24）。
 * @note 证书语义：成功时 `cert = XM_CERT_EXACT`（解可被精确验证）；本入口
 *       **不返回** `XM_CERT_INCONCLUSIVE`（"不知道"的情形由 `XM_CONVERGENCE`
 *       表达，而不是塞进证书）；失败时 `cert` **不被写出**。
 * @see XmNumberTheory_FieldPow()
 */
XmStatus XmNumberTheory_FieldDiscreteLog(const XmFieldCtx* ctx, const XmDlogArgs* args,
                                          uint32_t* x, XmCert* cert);

/**
 * @brief `F_p[x]` 多项式加法（两段式）。[STABLE]
 * @param[in]  a   左操作数（视图）。
 * @param[in]  b   右操作数（视图）。
 * @param[out] out 输出缓冲（两段式）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM a / b / out 为空。
 * @retval XM_INVALID_STATE 视图 / 缓冲的 `structSize` 不匹配。
 * @retval XM_DOMAIN    两视图的特征素数不一致，或系数越界（≥ p）。
 * @retval XM_OVERFLOW  容量不足（此时 `out->count` 写入**需求数**，`out->data`
 *                      **不写**）。
 * @retval XM_OOM       内存分配失败。
 * @note `out->cap == 0` 是**查询模式**（返回 XM_OK 并写入需求数）。
 * @note 系数低次在前；结果的首项系数**非零**（零系数被裁掉）。
 * @see XmNumberTheory_FieldPolyMul()
 */
XmStatus XmNumberTheory_FieldPolyAdd(const XmFPolyView* a, const XmFPolyView* b,
                                      XmFPolyBuf* out);

/**
 * @brief `F_p[x]` 多项式减法（两段式）。[STABLE]
 * @param[in]  a   被减数（视图）。
 * @param[in]  b   减数（视图）。
 * @param[out] out 输出缓冲（两段式）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM a / b / out 为空。
 * @retval XM_INVALID_STATE 视图 / 缓冲的 `structSize` 不匹配。
 * @retval XM_DOMAIN    两视图的特征素数不一致，或系数越界（≥ p）。
 * @retval XM_OVERFLOW  容量不足（此时 `out->count` 写入**需求数**）。
 * @retval XM_OOM       内存分配失败。
 * @note `out->cap == 0` 是**查询模式**（返回 XM_OK 并写入需求数）。
 * @see XmNumberTheory_FieldPolyAdd()
 */
XmStatus XmNumberTheory_FieldPolySub(const XmFPolyView* a, const XmFPolyView* b,
                                      XmFPolyBuf* out);

/**
 * @brief `F_p[x]` 多项式乘法（两段式）。[STABLE]
 * @param[in]  a   左操作数（视图）。
 * @param[in]  b   右操作数（视图）。
 * @param[out] out 输出缓冲（两段式）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM a / b / out 为空。
 * @retval XM_INVALID_STATE 视图 / 缓冲的 `structSize` 不匹配。
 * @retval XM_DOMAIN    两视图的特征素数不一致，或系数越界（≥ p）。
 * @retval XM_OVERFLOW  容量不足（此时 `out->count` 写入**需求数**）。
 * @retval XM_OOM       内存分配失败。
 * @note `out->cap == 0` 是**查询模式**（返回 XM_OK 并写入需求数）。
 * @note 系数逐项相乘后模 p 累加 ⇒ **任何输入下不溢出**（乘法用 64 位中间量）。
 * @see XmNumberTheory_FieldPolyAdd(), XmNumberTheory_FieldPolyDivMod()
 */
XmStatus XmNumberTheory_FieldPolyMul(const XmFPolyView* a, const XmFPolyView* b,
                                      XmFPolyBuf* out);

/**
 * @brief `F_p[x]` 多项式带余除法（两段式）。[STABLE]
 * @param[in]  a 被除数（视图）。
 * @param[in]  b 除数（视图；**不得为零多项式**）。
 * @param[out] q 商（两段式缓冲）。
 * @param[out] r 余数（两段式缓冲）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM a / b / q / r 为空。
 * @retval XM_INVALID_STATE 视图 / 缓冲的 `structSize` 不匹配。
 * @retval XM_DOMAIN    两视图的特征素数不一致，或系数越界（≥ p），或 b 为零多项式。
 * @retval XM_NUMERIC   除数的**声明末位系数**为 0 ⇒ 其首项系数在 `F_p` 上不可逆
 *                      （`XmFPolyView` 只要求「每项落在 `[0, p)`」，**允许**保留末尾
 *                      零系数 ⇒ 该分支**运行时可达**）。
 * @retval XM_OVERFLOW  容量不足（此时写入需求数；**不写**数据）。
 * @retval XM_OOM       内存分配失败。
 * @note 恒有 `a = q · b + r` 且 `deg(r) < deg(b)`（模 p 意义下唯一）。
 * @note 缓冲的 `cap == 0` 是**查询模式**（返回 XM_OK 并写入需求数）。
 * @see XmNumberTheory_FieldPolyGcd()
 */
XmStatus XmNumberTheory_FieldPolyDivMod(const XmFPolyView* a, const XmFPolyView* b,
                                         XmFPolyBuf* q, XmFPolyBuf* r);

/**
 * @brief `F_p[x]` 多项式的最大公约数（**首一**归一）。[STABLE]
 * @param[in]  a   左操作数（视图）。
 * @param[in]  b   右操作数（视图）。
 * @param[out] out 输出缓冲（两段式）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM a / b / out 为空。
 * @retval XM_INVALID_STATE 视图 / 缓冲的 `structSize` 不匹配（**版本不匹配** ——
 *                 调用方按另一版头编译 ⇒ **不是**「参数值非法」⇒ 与 `XM_BAD_PARAM`
 *                 分开；05 篇 §5 契约口径）。
 * @retval XM_DOMAIN    两视图的特征素数不一致，或系数越界（≥ p）。
 * @retval XM_OVERFLOW  容量不足（此时 `out->count` 写入**需求数**）。
 * @retval XM_OOM       内存分配失败。
 * @note 结果**首一**（首项系数 = 1）⇒ 唯一；`gcd(a, b) = 1 ⟺` 结果是常数多项式 1。
 * @note 两条输入**全为零** ⇒ 结果为零多项式（count = 0）。
 * @see XmNumberTheory_FieldPolyDivMod()
 */
XmStatus XmNumberTheory_FieldPolyGcd(const XmFPolyView* a, const XmFPolyView* b,
                                      XmFPolyBuf* out);

/**
 * @brief `F_p[x]` 多项式求值（Horner 规则）。[STABLE]
 * @param[in]  a   多项式（视图）。
 * @param[in]  x   自变量（∈ `[0, p)`）。
 * @param[out] out 结果（∈ `[0, p)`；失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM a / out 为空。
 * @retval XM_INVALID_STATE 视图的 `structSize` 不匹配。
 * @retval XM_DOMAIN    系数越界（≥ p）或 x ≥ p。
 * @note 零多项式的值为 0（`count == 0` ⇒ 结果 0）。
 * @see XmNumberTheory_FieldPolyMul()
 */
XmStatus XmNumberTheory_FieldPolyEval(const XmFPolyView* a, uint32_t x, uint32_t* out);

/**
 * @brief 判定 `F_p[x]` 多项式是否不可约。[STABLE]
 * @param[in]  a              多项式（视图）。
 * @param[out] is_irreducible 结果：0（可约）或 1（不可约）（失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM a / is_irreducible 为空。
 * @retval XM_INVALID_STATE 视图的 `structSize` 不匹配（**版本不匹配** ⇒ **不是**
 *                 「参数值非法」⇒ 与 `XM_BAD_PARAM` 分开；05 篇 §5 契约口径）。
 * @retval XM_DOMAIN    系数越界（≥ p）。
 * @retval XM_NUMERIC   视图的**声明末位系数**为 0 ⇒ Rabin 判据的取模除数首项系数
 *                      在 `F_p` 上不可逆（视图**允许**保留末尾零系数 ⇒ 该分支
 *                      **运行时可达**）。
 * @retval XM_OOM       内存分配失败。
 * @note 判据（Rabin）：`f` 不可约 ⟺ `x^(p^d) ≡ x (mod f)` 且对 `d` 的每个素因子
 *       `ℓ` 有 `gcd(x^(p^(d/ℓ)) - x, f) = 1`（`d = deg f`）。
 * @note 次数 0 的常数多项式是**单位元**，**不是**不可约元（`is_irreducible = 0`）；
 *       次数 1 的非零多项式不可约。
 * @note 零多项式**不是**不可约（`is_irreducible = 0`）。
 * @see XmNumberTheory_FieldNewFpk()
 */
XmStatus XmNumberTheory_FieldPolyIsIrreducible(const XmFPolyView* a, int32_t* is_irreducible);

#ifdef __cplusplus
} /* extern "C" */
#endif

#endif /* XMATH_NUMBERTHEORY_FIELD_H */
