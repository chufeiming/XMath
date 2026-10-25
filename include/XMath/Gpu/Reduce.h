/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Reduce.h
 *  模块:   gpu（横切-G GPU 加速） / reduce（归约与批处理核）
 *  职责:   f64 缓冲上的通用归约（sum/min/max/norm2/mean）与批处理核
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 归约顺序必须可声明（03 篇 §8 范式 7）**：本层提供三种**完全确定**的
 *      结合序（树形 / 固定顺序 / 补偿），三者都**不依赖线程调度、不依赖设备**
 *      ⇒ 在 CPU 参考后端上三者都**逐位可复现**；差异只在**误差量级**，不在可复现性。
 *      ⇒ 本层对误差界采取的口径是「**固定结合序 ⇒ 位级可复现**」，并给出**可证的
 *      前向误差界**（Higham 的 γ 因子），而不是用 `XM_CERT_UNVERIFIED` 一笔带过。
 *
 *      **R2 误差界必须是真的上界（03 篇 §3.1）**：归约的界按
 *      `|fl(Σ) − Σ| ≤ γ_k·Σ|x_i|` 给出（`γ_k = k·u/(1−k·u)`，`u = 2⁻⁵³`）；
 *      `Σ|x_i|` 本身用**补偿求和**算并按 `/(1−γ_c)` 取上界 ⇒ 界不含"约等于"。
 *      `min` / `max` **不做任何算术**（只是挑一个已有的输入值）⇒ 误差**恒为 0**、
 *      可判定性为 `XM_CERT_EXACT`。
 *
 *      **R3 无 GPU 时走 CPU 参考后端，且回退必须可观测**（17 篇 §4.4）：归约**不是
 *      失败**（返回正确结果），但结果里 `backend == XM_GPU_BACKEND_CPU_REF` 且
 *      `flags` 必置 `XM_GPU_FLAG_FALLBACK_CPU` ⇒ 调用方能分清「算的是 CPU 还是 GPU」。
 *      `policy.requireDevice == 1` 时**不允许回退** ⇒ 失败（`XM_UNSUPPORTED`）。
 *
 *      **R4 失败不写出参（22 篇 §3.1）**：所有入口都是「内部工作区算完 → 最后一次性
 *      提交」⇒ `result` / `err` / `info` 在失败路径上**逐字节保持调用方的原值**；
 *      唯一的例外是 `XM_OVERFLOW`（两段式容量契约）：它**必须**写出需求数。
 *------------------------------------------------------------------------------
 *  依赖:   gpu/device（XmGpuPolicy、XmGpuResultInfo）、core/precision（XmErrBound）、
 *          core/status（XmStatus）
 *  导出:   XmGpuReduceKind、XmGpu_ReduceSum、XmGpu_ReduceMin、XmGpu_ReduceMax、
 *          XmGpu_ReduceNorm2、XmGpu_ReduceMean、XmGpu_BatchAskCapacity、
 *          XmGpu_BatchApply
 *  不变量: ① 成功路径上 `result` / `err` / `info` **全写**；失败路径上**全不写**；
 *          ② `info->backend == XM_GPU_BACKEND_CPU_REF` ⇒ `info->flags` 必置
 *             `XM_GPU_FLAG_FALLBACK_CPU`；
 *          ③ 同一输入 + 同一策略 + 同一构建 ⇒ 同一 `reduceOrder` 下**逐位相同**；
 *          ④ `count == 0` ⇒ sum = 0、min = +inf、max = −inf、norm2 = 0（**单位元**），
 *             mean ⇒ `XM_DOMAIN`（空集的均值**未定义**，不是数值失效）
 *  线程:   immutable（纯函数，无状态；不触碰任何全局可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-25  rev1  初版（W-GPU：横切-G 归约与批处理核首批；**公共头先行**）
 *============================================================================*/
#ifndef XMATH_GPU_REDUCE_H
#define XMATH_GPU_REDUCE_H

#include "XMath/Gpu/Device.h"

#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"

#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/**
 * @brief 归约族（**只做通用逐元素 / 归约操作**，不承载任何数学语义）。[EVOLVING]
 * @note **稳定级取 `[EVOLVING]` 的理由**（23 篇 §3 五件套第 2 件「稳定级」）：
 *       ① **当前为何不能冻结**——归约族的**集合**是否还缺（如「加权归约」「中位数」）
 *       尚未裁定；且 oracle 反查是**按族**分档的（17 篇 §4.3）⇒ 族的划分一旦变动，
 *       门禁分档也要跟着变；
 *       ② **冻结条件**——归约族集合定稿、且各族的 oracle 分档经单元断言钉住后，随 ABI
 *       基线重生成保持不变 ⇒ 再改标 `[STABLE]`。
 */
typedef enum XmGpuReduceKind {
    XM_GPU_REDUCE_KIND_SUM = 0,   ///< 求和
    XM_GPU_REDUCE_KIND_MIN = 1,   ///< 最小值
    XM_GPU_REDUCE_KIND_MAX = 2,   ///< 最大值
    XM_GPU_REDUCE_KIND_NORM2 = 3, ///< 2-范数（`sqrt(Σ x_i²)`）
    XM_GPU_REDUCE_KIND_MEAN = 4   ///< 均值（`Σ x_i / n`；**空集未定义** ⇒ `XM_DOMAIN`）
} XmGpuReduceKind;

/**
 * @brief 求和（**固定结合序 ⇒ 位级可复现**；误差界按 Higham 的 γ 因子给出）。[EVOLVING]
 * @param[in]  policy 执行策略（NULL ⇒ 默认策略：树形归约、允许回退、确定性 `DET_NONE`）。
 * @param[in]  values 输入缓冲（`count` 个 f64；`count == 0` 时可为 NULL）。
 * @param[in]  count  元素个数（须 >= 0）。
 * @param[out] result 求和结果；失败时不写。
 * @param[out] err    误差上界；失败时不写。
 * @param[out] info   结果信息（后端 / 确定性 / 标志位）；失败时不写。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_OK         求和成功；`result` / `err` / `info` 已写入。
 * @retval XM_BAD_PARAM  出参为空、`count < 0`、`count > 0` 但 `values` 为空、策略字段
 *                       非法（`structSize` 不匹配 / 枚举越界 / `batchSize < 0`），或输入
 *                       中含 **NaN**（03 篇 §5.1：NaN 入参判坏参数）。
 * @retval XM_DOMAIN    输入中含 **±Inf**（本层的定义域是**有限实数**；±Inf 的求和是
 *                       极限值，其误差界无意义 ⇒ 03 篇 §5.1：超出定义域按 `XM_DOMAIN`）。
 * @retval XM_NUMERIC   运算中产生 ±Inf（上溢）⇒ 结果不可信（03 篇 §5.1）。
 * @retval XM_UNSUPPORTED `policy->requireDevice == 1` 但**本构型没有 GPU 设备**
 *                       （17 篇 §4.4：调用方明确要求「必须在 GPU 上」⇒ 不允许回退）。
 * @note **求和顺序（三种模式，完全确定）**：`TREE` = 对 `[0,n)` 递归二分
 *       （`mid = lo + (hi−lo)/2`），结果 = 左子树 + 右子树；`SEQUENTIAL` = 严格从左到右；
 *       `COMPENSATED` = Neumaier 补偿求和（从左到右）。⇒ 结合序**只由 `count` 决定**，
 *       与线程调度、设备、批大小**都无关** ⇒ 同输入同构建**逐位可复现**。
 * @note **误差界（E1 舍入 + E2 消去的诚实暴露）**：`err->abs` 是
 *       `γ_k·Σ|x_i|`（`k` = 该结合序的累积次数；`Σ|x_i|` 用补偿求和算并按 `/(1−γ_c)`
 *       取上界）⇒ **绝对**界覆盖相消情形；`err->rel` 是 `err->abs / |result|`
 *       （`result == 0` 时为 `+inf`）⇒ 按 D-22 有效上界 = `max(abs, rel·|value|)`。
 * @note **可判定性**：严格构型（`XM_FP_FAST == 0`）给 `XM_CERT_BOUNDED`（界有效）；
 *       快速构型（`XM_FP_FAST == 1`）下「每次运算只舍入一次」的前提失效 ⇒ 界给
 *       `+inf`（误差界未知，03 篇 §3.3）且 `cert` 降为 `XM_CERT_UNVERIFIED`。
 * @note **稳定级取 `[EVOLVING]` 的理由**（23 篇 §3 五件套第 2 件「稳定级」）：
 *       ① **当前为何不能冻结**——本入口的**误差界口径**（γ 因子 vs 补偿求和的 γ_c）
 *       尚未随 GPU 后端落地而最终裁定，且 GPU 路径的界要按 17 篇 §4.3 **放宽** ⇒ 界
 *       的口径在两个后端上还不统一；
 *       ② **冻结条件**——两种后端的误差界口径统一、且经单元断言（含 oracle 反查）钉住
 *       后，随 ABI 基线重生成保持不变 ⇒ 再改标 `[STABLE]`。
 * @warning 本路径属于**非确定性路径族**（D-07）：GPU 后端上的同一入口**不纳入**
 *          03 篇 §6 的位级可复现承诺（GPU 端 FMA 不可关）；本版走 CPU 参考后端时
 *          **逐位可复现**，该性质**不随**未来 GPU 后端自动继承。
 * @see XmGpu_ReduceMin(), XmGpu_ReduceMax(), XmGpu_ReduceNorm2(), XmGpu_ReduceMean(),
 *      XmGpu_OracleCheck()
 */
XmStatus XmGpu_ReduceSum(const XmGpuPolicy* policy, const double* values, int64_t count,
                          double* result, XmErrBound* err, XmGpuResultInfo* info);

/**
 * @brief 取最小值（**不做任何算术** ⇒ 误差恒为 0，可判定性 `XM_CERT_EXACT`）。[EVOLVING]
 * @param[in]  policy 执行策略（NULL ⇒ 默认策略）。
 * @param[in]  values 输入缓冲（`count` 个 f64；`count == 0` 时可为 NULL）。
 * @param[in]  count  元素个数（须 >= 0）。
 * @param[out] result 最小值；失败时不写。`count == 0` 时写 **+inf**（单位元）。
 * @param[out] err    误差上界；失败时不写（本入口恒为 `{0, 0}`）。
 * @param[out] info   结果信息；失败时不写。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_OK         取最小值成功；`result` / `err` / `info` 已写入。
 * @retval XM_BAD_PARAM  出参为空、`count < 0`、`count > 0` 但 `values` 为空、策略字段
 *                       非法，或输入中含 NaN。
 * @retval XM_DOMAIN    输入中含 ±Inf。
 * @retval XM_UNSUPPORTED `policy->requireDevice == 1` 但本构型没有 GPU 设备。
 * @note **为什么误差恒为 0**：最小值就是**某个输入值本身**（不做算术 ⇒ 无舍入）⇒
 *       `err = {0, 0}`、`cert = XM_CERT_EXACT`（03 篇 §3.1：两者皆 0 **只**表示精确）。
 * @note **空归约**：`count == 0` ⇒ `result = +inf`（单位元，17 篇 §5）。
 * @note **稳定级取 `[EVOLVING]` 的理由**（23 篇 §3 五件套第 2 件「稳定级」）：
 *       ① **当前为何不能冻结**——`±0` 的取法（`min(+0, −0)` 取哪一个）与 NaN 的传播
 *       口径随 GPU 后端落地后可能需要细化（GPU 上 NaN 的比较语义与 CPU 一致性待验证）；
 *       ② **冻结条件**——边界值语义定稿、且经单元断言钉住后，随 ABI 基线重生成保持
 *       不变 ⇒ 再改标 `[STABLE]`。
 * @warning 本路径属于**非确定性路径族**（D-07）：GPU 后端上的同一入口**不纳入**
 *          03 篇 §6 的位级可复现承诺。
 * @see XmGpu_ReduceSum(), XmGpu_ReduceMax()
 */
XmStatus XmGpu_ReduceMin(const XmGpuPolicy* policy, const double* values, int64_t count,
                          double* result, XmErrBound* err, XmGpuResultInfo* info);

/**
 * @brief 取最大值（**不做任何算术** ⇒ 误差恒为 0，可判定性 `XM_CERT_EXACT`）。[EVOLVING]
 * @param[in]  policy 执行策略（NULL ⇒ 默认策略）。
 * @param[in]  values 输入缓冲（`count` 个 f64；`count == 0` 时可为 NULL）。
 * @param[in]  count  元素个数（须 >= 0）。
 * @param[out] result 最大值；失败时不写。`count == 0` 时写 **−inf**（单位元）。
 * @param[out] err    误差上界；失败时不写（本入口恒为 `{0, 0}`）。
 * @param[out] info   结果信息；失败时不写。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_OK         取最大值成功；`result` / `err` / `info` 已写入。
 * @retval XM_BAD_PARAM  出参为空、`count < 0`、`count > 0` 但 `values` 为空、策略字段
 *                       非法，或输入中含 NaN。
 * @retval XM_DOMAIN    输入中含 ±Inf。
 * @retval XM_UNSUPPORTED `policy->requireDevice == 1` 但本构型没有 GPU 设备。
 * @note **空归约**：`count == 0` ⇒ `result = −inf`（单位元，17 篇 §5）。
 * @note **稳定级取 `[EVOLVING]` 的理由**（23 篇 §3 五件套第 2 件「稳定级」）：
 *       ① **当前为何不能冻结**——`±0` 的取法与 NaN 的传播口径随 GPU 后端落地后可能
 *       需要细化；
 *       ② **冻结条件**——边界值语义定稿、且经单元断言钉住后，随 ABI 基线重生成保持
 *       不变 ⇒ 再改标 `[STABLE]`。
 * @warning 本路径属于**非确定性路径族**（D-07）：GPU 后端上的同一入口**不纳入**
 *          03 篇 §6 的位级可复现承诺。
 * @see XmGpu_ReduceSum(), XmGpu_ReduceMin()
 */
XmStatus XmGpu_ReduceMax(const XmGpuPolicy* policy, const double* values, int64_t count,
                          double* result, XmErrBound* err, XmGpuResultInfo* info);

/**
 * @brief 取 2-范数（`sqrt(Σ x_i²)`；**通用操作，不承载数学语义**）。[EVOLVING]
 * @param[in]  policy 执行策略（NULL ⇒ 默认策略）。
 * @param[in]  values 输入缓冲（`count` 个 f64；`count == 0` 时可为 NULL）。
 * @param[in]  count  元素个数（须 >= 0）。
 * @param[out] result 2-范数；失败时不写。`count == 0` 时写 0（单位元）。
 * @param[out] err    误差上界；失败时不写。
 * @param[out] info   结果信息；失败时不写。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_OK         求 2-范数成功；`result` / `err` / `info` 已写入。
 * @retval XM_BAD_PARAM  出参为空、`count < 0`、`count > 0` 但 `values` 为空、策略字段
 *                       非法，或输入中含 NaN。
 * @retval XM_DOMAIN    输入中含 ±Inf。
 * @retval XM_NUMERIC   运算中产生 ±Inf（平方或求和上溢）⇒ 结果不可信。
 * @retval XM_UNSUPPORTED `policy->requireDevice == 1` 但本构型没有 GPU 设备。
 * @note **误差界**：`|fl(√(fl(Σ fl(x_i²)))) − ‖x‖₂| ≤ (γ_k + 2u)·√(Σ x_i²)`，
 *       其中 `Σ x_i²` 的上界由**补偿求和**给出并按 `/(1−γ_c)(1−u)` 取上界
 *       （平方本身的舍入与求和的舍入各占一份）。
 * @note **稳定级取 `[EVOLVING]` 的理由**（23 篇 §3 五件套第 2 件「稳定级」）：
 *       ① **当前为何不能冻结**——本入口的**范数口径**（是否要提供 1-范数 / 无穷范数 /
 *       稳定化范数）与**误差界口径**都尚未最终裁定；
 *       ② **冻结条件**——范数族与误差界口径定稿、且经单元断言钉住后，随 ABI 基线重生成
 *       保持不变 ⇒ 再改标 `[STABLE]`。
 * @warning 本路径属于**非确定性路径族**（D-07）：GPU 后端上的同一入口**不纳入**
 *          03 篇 §6 的位级可复现承诺。
 * @see XmGpu_ReduceSum()
 */
XmStatus XmGpu_ReduceNorm2(const XmGpuPolicy* policy, const double* values, int64_t count,
                            double* result, XmErrBound* err, XmGpuResultInfo* info);

/**
 * @brief 取均值（`Σ x_i / n`；**空集的均值未定义** ⇒ `XM_DOMAIN`）。[EVOLVING]
 * @param[in]  policy 执行策略（NULL ⇒ 默认策略）。
 * @param[in]  values 输入缓冲（`count` 个 f64；`count == 0` 时可为 NULL）。
 * @param[in]  count  元素个数（须 >= 0）。
 * @param[out] result 均值；失败时不写。
 * @param[out] err    误差上界；失败时不写。
 * @param[out] info   结果信息；失败时不写。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_OK         求均值成功；`result` / `err` / `info` 已写入。
 * @retval XM_BAD_PARAM  出参为空、`count < 0`、`count > 0` 但 `values` 为空、策略字段
 *                       非法，或输入中含 NaN。
 * @retval XM_DOMAIN    输入中含 ±Inf，**或 `count == 0`**（空集的均值**不存在** ⇒
 *                       定义域外，**不是**数值失效）。
 * @retval XM_NUMERIC   运算中产生 ±Inf（上溢）⇒ 结果不可信。
 * @retval XM_UNSUPPORTED `policy->requireDevice == 1` 但本构型没有 GPU 设备。
 * @note **误差界**：`|fl(Σ/n) − (Σ/n)| ≤ (γ_k + u)·Σ|x_i| / n`（求和的界 + 一次除法舍入）。
 * @note **稳定级取 `[EVOLVING]` 的理由**（23 篇 §3 五件套第 2 件「稳定级」）：
 *       ① **当前为何不能冻结**——均值的**定义口径**（是否要用「补偿均值」而不是
 *       「先求和再除」）尚未裁定；两者在极端量级下末位不同；
 *       ② **冻结条件**——均值口径定稿、且经单元断言钉住后，随 ABI 基线重生成保持不变
 *       ⇒ 再改标 `[STABLE]`。
 * @warning 本路径属于**非确定性路径族**（D-07）：GPU 后端上的同一入口**不纳入**
 *          03 篇 §6 的位级可复现承诺。
 * @see XmGpu_ReduceSum()
 */
XmStatus XmGpu_ReduceMean(const XmGpuPolicy* policy, const double* values, int64_t count,
                           double* result, XmErrBound* err, XmGpuResultInfo* info);

/**
 * @brief 查询批处理核**需要的输出容量**（两段式容量契约的第一段）。[EVOLVING]
 * @param[in]  policy    执行策略（NULL ⇒ 默认策略）。
 * @param[in]  count     输入元素个数（须 >= 0）。
 * @param[out] capacity  **需要的输出元素数**（= 批次数）；失败时不写。
 * @param[out] batchSize **实际采用的批大小**（`policy->batchSize == 0` 时由实现选取）；
 *                      可为 NULL（不关心则传 NULL）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_OK         容量查询成功；`capacity` 已写入。
 * @retval XM_BAD_PARAM  `capacity` 为空，或 `count < 0`，或策略字段非法。
 * @note **为什么需要它**：`XmGpu_BatchApply` 的输出长度是**批次数**，而批次数取决于
 *       **实现选取的批大小**（`policy->batchSize == 0` 时）⇒ 调用方**必须**先查容量
 *       再分配缓冲（01 篇 §5：缓冲区类接口统一两段式）。
 * @note **稳定级取 `[EVOLVING]` 的理由**（23 篇 §3 五件套第 2 件「稳定级」）：
 *       ① **当前为何不能冻结**——默认批大小的**选取策略**（是否按元素个数分档）尚未
 *       裁定 ⇒ `capacity` 的具体数值在策略定稿前可能变；
 *       ② **冻结条件**——批大小选取策略定稿、且经单元断言钉住后，随 ABI 基线重生成
 *       保持不变 ⇒ 再改标 `[STABLE]`。
 * @warning 本路径属于**非确定性路径族**（D-07）：容量查询本身确定，但它描述的是 GPU
 *          批处理路径的形状，而 GPU 路径**不纳入** 03 篇 §6 的位级可复现承诺。
 * @see XmGpu_BatchApply()
 */
XmStatus XmGpu_BatchAskCapacity(const XmGpuPolicy* policy, int64_t count, int64_t* capacity,
                                 int64_t* batchSize);

/**
 * @brief 批处理核（把一批**独立**的小问题按批大小分批执行）。[EVOLVING]
 * @param[in]  policy   执行策略（NULL ⇒ 默认策略）。
 * @param[in]  in       输入缓冲（`count` 个 f64；`count == 0` 时可为 NULL）。
 * @param[in]  count    输入元素个数（须 >= 0）。
 * @param[out] out      输出缓冲（每批一个结果；长度须 >= 需求容量）。
 * @param[in]  capacity `out` 缓冲的容量（元素数）。
 * @param[out] written  实际写入的元素数；**`XM_OVERFLOW` 时写需求数**（E1）。
 * @param[out] err      误差上界（对**每个**输出元素均成立）；失败时不写。
 * @param[out] info     结果信息；失败时不写。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_OK         批处理成功；`out` 的前 `written` 个元素与 `err` / `info` 已写入。
 * @retval XM_BAD_PARAM  出参为空、`count < 0`、`count > 0` 但 `in` 为空、策略字段非法，
 *                       或输入中含 NaN。
 * @retval XM_DOMAIN    输入中含 ±Inf。
 * @retval XM_NUMERIC   运算中产生 ±Inf（批内求和上溢）⇒ 结果不可信。
 * @retval XM_UNSUPPORTED `policy->requireDevice == 1` 但本构型没有 GPU 设备。
 * @retval XM_OVERFLOW  `capacity` 小于需求容量 ⇒ **`written` 写需求数**（E1：扩容是
 *                       调用方唯一的下一步）；`out` 的内容**调用方不得依赖**。
 * @retval XM_OOM       无法分配内部工作区（批结果的暂存）⇒ **不写** `out` / `err` /
 *                       `info`（22 篇 §3.1；03 篇 §5.1.1：内存不足是 FATAL 级）。
 * @note **批语义**：`count` 个元素按批大小切成 `batchCount = ceil(count / batchSize)`
 *       批；**每批独立求和**，批结果依次写入 `out[0..batchCount)`。批内元素互不依赖、
 *       批与批之间也互不依赖 ⇒ 批次划分**不引入**额外不确定性（不确定性只来自核内归约，
 *       17 篇 §4.6）；但**批大小会改变归约分块** ⇒ 批大小属于「可复现条件」的一部分。
 * @note **需求容量**：`XmGpu_BatchAskCapacity(policy, count, &cap, nullptr)` 给出。
 * @note **稳定级取 `[EVOLVING]` 的理由**（23 篇 §3 五件套第 2 件「稳定级」）：
 *       ① **当前为何不能冻结**——批处理的**语义**（每批一个求和）是否要扩展为「每批
 *       一个独立小问题（可插拔的核）」尚未裁定 ⇒ 输出元素的含义可能变；
 *       ② **冻结条件**——批语义定稿、且经单元断言钉住后，随 ABI 基线重生成保持不变
 *       ⇒ 再改标 `[STABLE]`。
 * @warning 本路径属于**非确定性路径族**（D-07）：GPU 后端上的同一入口**不纳入**
 *          03 篇 §6 的位级可复现承诺。
 * @see XmGpu_BatchAskCapacity()
 */
XmStatus XmGpu_BatchApply(const XmGpuPolicy* policy, const double* in, int64_t count,
                          double* out, int64_t capacity, int64_t* written, XmErrBound* err,
                          XmGpuResultInfo* info);

#ifdef __cplusplus
} /* extern "C" */
#endif

#endif /* XMATH_GPU_REDUCE_H */
