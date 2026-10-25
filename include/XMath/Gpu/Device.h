/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Device.h
 *  模块:   gpu（横切-G GPU 加速） / device（设备、上下文与能力探测）
 *  职责:   设备枚举 / 能力探测 / 上下文生命周期 / 精度自检 / 结果路径标识
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 本层的第一职责是「说清这次算的是谁」，不是「跑得快」**
 *      （17 篇 §1.1 第 1/3 条 + D-07）：GPU 路径是**显式的非确定性路径** ⇒ 结果里
 *      必须带**后端标识**与**确定性标识** ⇒ 调用方不看文档也能在代码里判断
 *      「这次是 CPU 参考后端还是 GPU」。⇒ 本头把 `backend` / `determinism` /
 *      `flags` 三者放进结果结构，**任何**归约入口都返回它们。
 *
 *      **R2 能力探测不得假阳性**（17 篇 §4.4 第 3 条 + ADR-3 零强制外部依赖）：
 *      编译期能力宏 `XM_HAVE_CUDA` 只是**构建开关**，**不等于**「本构建有可用的 GPU 后端」
 *      ⇒ `XmGpu_Capabilities().hasGpuBackend` 回答的是**运行期**事实
 *      （03 篇 §3.5）⇒ 在没有实现 GPU 后端的构型里它**必须**是 0。
 *      ⇒ 这条是本层的诚实性底座：**能力探测为 1 而实际没有设备** = 假阳性 = 不可接受。
 *
 *      **R3 无 GPU 时的透明回退必须可观测**（17 篇 §4.4）：回退**不是失败**
 *      （归约照常返回正确结果），但结果里**必须**带 `XM_GPU_FLAG_FALLBACK_CPU`
 *      ⇒ 「用户以为在用 GPU、实际是 CPU」这种性能误判被结构上排除。
 *
 *      **R4 上下文必须显式创建 / 销毁，禁全局隐式上下文**（17 篇 §4.7 +
 *      24 篇 §4 禁全局可变状态）：`XmGpuContext` 是**不透明句柄**，布局私有；
 *      上下文**不是线程安全的**（同一上下文不得并发提交）。
 *------------------------------------------------------------------------------
 *  依赖:   core/precision（XmErrBound、XmCert）、core/status（XmStatus、状态码段）
 *  导出:   XmGpuBackend、XmGpuDeterminism、XmGpuReduceOrder、XmGpuPrecisionMode、
 *          XmGpuDeviceInfo、XmGpuCapabilities、XmGpuPolicy、XmGpuPrecisionStatus、
 *          XmGpuResultInfo、XmGpuContext、XM_GPU_BACKEND_MASK_*、XM_GPU_FLAG_*、
 *          XM_GPU_DEVICE_LOST、XmGpu_Capabilities、XmGpu_DeviceCount、
 *          XmGpu_DeviceInfo、XmGpu_ContextCreate、XmGpu_ContextDestroy、
 *          XmGpu_PrecisionStatus
 *  不变量: ① `XmGpu_Capabilities().hasGpuBackend == 1` ⇒ 本构建**确实**含可用的
 *             GPU 后端（无实现 ⇒ 恒为 0，不许假阳性）；
 *          ② `XmGpu_DeviceCount()` 返回的设备数与 `XmGpu_DeviceInfo` 可查的设备数
 *             **逐条一致**（无设备 ⇒ 计数 0）；
 *          ③ 归约结果的 `backend` 与 `flags` 的 `FALLBACK_CPU` 位**自洽**：
 *             `backend == XM_GPU_BACKEND_CPU_REF` ⇒ `FALLBACK_CPU` 必置位；
 *          ④ 失败路径**不写**任何出参（22 篇 §3.1）；成功路径 `result` / `err` /
 *             `info` **要么全写、要么全不写**（17 篇 §5.1 第 2 条）
 *  线程:   immutable（纯查询，无状态）；上下文 confined（同一上下文不得并发提交）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-25  rev1  初版（W-GPU：横切-G 设备抽象层首批；**公共头先行**）
 *============================================================================*/
#ifndef XMATH_GPU_DEVICE_H
#define XMATH_GPU_DEVICE_H

#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"

#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ───────────────────────────────────────────────────────────────────────────
 * 后端标识（**运行期**能力；与编译期宏 `XM_HAVE_*` 不可混用，03 篇 §3.5）
 * ──────────────────────────────────────────────────────────────────────── */

/**
 * @brief 后端标识（数值与枚举值**一一对应**，位掩码见 `XM_GPU_BACKEND_MASK_*`）。[EVOLVING]
 * @note **本版只有 CPU 参考后端可用**：CUDA / cuBLAS / Kokkos 三个取值**只占号**
 *       （枚举值一经发布即不得重排，01 篇 §6）⇒ **枚举里存在某个值 ≠ 本构建有该后端**
 *       ⇒ 是否有后端**必须查** `XmGpu_Capabilities()`。
 * @note **稳定级取 `[EVOLVING]` 的理由**（23 篇 §3 五件套第 2 件「稳定级」）：
 *       ① **当前为何不能冻结**——本枚举的**取值集合**（是否新增 SYCL / ROCm 等后端）
 *       尚未裁定，且 `XM_GPU_BACKEND_CUBLAS` / `XM_GPU_BACKEND_KOKKOS` 在本版**只占号**、
 *       语义（是「第三方库对接」还是「性能可移植后端」）未落地 ⇒ 冻结即冻结住一个
 *       还会变的契约；
 *       ② **冻结条件**——后端取值集合定稿（每个取值都有明确的「对接形态」与「缺后端时
 *       的语义」）**且**随**负责人统一重生成 ABI 基线**后保持不变 ⇒ 再改标 `[STABLE]`。
 */
typedef enum XmGpuBackend {
    XM_GPU_BACKEND_CPU_REF = 0,  ///< CPU 参考后端（**内置、恒可用**；本版的默认路径）
    XM_GPU_BACKEND_CUDA    = 1,  ///< CUDA 后端（**本版未实现**；仅占号）
    XM_GPU_BACKEND_CUBLAS  = 2,  ///< cuBLAS 对接（**本版未实现**；仅占号）
    XM_GPU_BACKEND_KOKKOS  = 3   ///< Kokkos 性能可移植后端（**本版未实现**；仅占号）
} XmGpuBackend;

/// 后端能力位掩码：位 i 对应 `XmGpuBackend` 的枚举值 i
#define XM_GPU_BACKEND_MASK_CPU_REF 0x00000001u  ///< CPU 参考后端（**恒在位**）
#define XM_GPU_BACKEND_MASK_CUDA    0x00000002u  ///< CUDA 后端（**本版恒不在位**）
#define XM_GPU_BACKEND_MASK_CUBLAS  0x00000004u  ///< cuBLAS 对接（**本版恒不在位**）
#define XM_GPU_BACKEND_MASK_KOKKOS  0x00000008u  ///< Kokkos 后端（**本版恒不在位**）

/**
 * @brief 确定性模式（**承诺**，不是事实；事实由结果里的 `determinism` 字段回报）。[EVOLVING]
 * @note **稳定级取 `[EVOLVING]` 的理由**（23 篇 §3 五件套第 2 件「稳定级」）：
 *       ① **当前为何不能冻结**——`XM_GPU_DET_VERIFIED` 的**验收口径**（「附带 CPU oracle
 *       反查」是否要求 oracle 必须在**异构后端**上跑才算数）在本版尚未裁定：本版无 GPU
 *       ⇒ oracle 与被测**同源** ⇒ 反查的判别力有限 ⇒ 「VERIFIED」的含义待定；
 *       ② **冻结条件**——`VERIFIED` 的验收口径定稿（并在公共头写明「同源时是否仍算
 *       VERIFIED」）**且**随 ABI 基线重生成后保持不变 ⇒ 再改标 `[STABLE]`。
 */
typedef enum XmGpuDeterminism {
    XM_GPU_DET_NONE = 0,         ///< 不做任何确定性承诺（**默认**）
    XM_GPU_DET_REPRODUCIBLE = 1, ///< 固定归约顺序 ⇒ 同输入同构建**逐位可复现**
    XM_GPU_DET_VERIFIED = 2      ///< 在 REPRODUCIBLE 之上，附带 CPU oracle 反查
} XmGpuDeterminism;

/**
 * @brief 归约顺序（**求和顺序必须可声明**，03 篇 §8 范式 7）。[EVOLVING]
 * @note 三种模式的**结合序**在本层是**完全确定**的（不依赖线程调度、不依赖设备）⇒
 *       在 CPU 参考后端上三者都**逐位可复现**；差异只在**误差量级**，不在**可复现性**。
 * @note **稳定级取 `[EVOLVING]` 的理由**（23 篇 §3 五件套第 2 件「稳定级」）：
 *       ① **当前为何不能冻结**——本枚举**是否需要新增**「分块累加」「成对累加」等模式
 *       尚未裁定；且各模式的**误差界口径**（本版按 Higham 的 γ 因子给出）是否要随 GPU
 *       后端落地而调整，也未定 ⇒ 冻结即冻结住一个还会变的契约；
 *       ② **冻结条件**——归约顺序集合定稿、且各模式的误差界口径经单元断言钉住后，
 *       随 ABI 基线重生成保持不变 ⇒ 再改标 `[STABLE]`。
 */
typedef enum XmGpuReduceOrder {
    XM_GPU_REDUCE_TREE = 0,        ///< 树形归约（**默认**；结合序完全由元素个数决定）
    XM_GPU_REDUCE_SEQUENTIAL = 1,  ///< 固定顺序（严格从左到右；最慢、误差最大）
    XM_GPU_REDUCE_COMPENSATED = 2  ///< 补偿求和（Neumaier；精度最高）
} XmGpuReduceOrder;

/**
 * @brief 精度模式（**请求的模式**与**实际生效的模式**是两个字段，见 §2.4）。[EVOLVING]
 * @note **稳定级取 `[EVOLVING]` 的理由**（23 篇 §3 五件套第 2 件「稳定级」）：
 *       ① **当前为何不能冻结**——`REDUCED` 的**粒度**（是否要区分 TF32 / BF16 / FP16）
 *       尚未裁定（17 篇 §4.2 只写行为要求、不写具体 API 名）⇒ 枚举取值集合还可能增长；
 *       ② **冻结条件**——降精度模式的枚举集合定稿（每种模式有明确的尾数位数定义）
 *       **且**随 ABI 基线重生成后保持不变 ⇒ 再改标 `[STABLE]`。
 */
typedef enum XmGpuPrecisionMode {
    XM_GPU_PREC_UNKNOWN = 0,  ///< 未知（后端不提供查询能力）
    XM_GPU_PREC_FULL = 1,     ///< 全精度（f64：53 位有效尾数）
    XM_GPU_PREC_REDUCED = 2   ///< 降精度（尾数被截断；**本版不可达**）
} XmGpuPrecisionMode;

/* ───────────────────────────────────────────────────────────────────────────
 * 设备、上下文与结果信息
 * ──────────────────────────────────────────────────────────────────────── */

/**
 * @brief 设备信息（**运行期**查询所得；非零设备在无 GPU 构型下不存在）。[EVOLVING]
 * @note **稳定级取 `[EVOLVING]` 的理由**（23 篇 §3 五件套第 2 件「稳定级」）：
 *       ① **当前为何不能冻结**——设备信息字段集合**依赖未落地的 GPU 后端**
 *       （显存、带宽、计算能力、驱动版本各自是否入表尚未裁定）⇒ 字段集合还可能增补；
 *       ② **冻结条件**——GPU 后端的设备信息字段集合定稿、且经单元断言钉住后，随 ABI
 *       基线重生成保持不变 ⇒ 再改标 `[STABLE]`。
 */
typedef struct XmGpuDeviceInfo {
    uint32_t structSize;                     ///< 调用方必须填 `sizeof(XmGpuDeviceInfo)`
    int32_t  deviceIndex;                    ///< 设备序号（>= 0）
    char     name[64];                       ///< 设备名（ASCII，NUL 结尾）
    int64_t  globalMemoryBytes;              ///< 全局显存字节数（0 = 未知）
    int64_t  memoryBandwidthBytesPerSec;     ///< 显存带宽（估计值；0 = 未知）
    int32_t  computeMajor;                  ///< 计算能力主版本（0 = 未知）
    int32_t  computeMinor;                  ///< 计算能力次版本（0 = 未知）
    uint8_t  supportsFullPrecisionOnly;      ///< 1 = 该设备**只能**全精度（无降精度模式）
    uint8_t  reducedPrecisionForced;         ///< 1 = 设备 / 驱动**强制**降精度且不可关
    uint8_t  reserved[6];                   ///< 保留；必须置 0
} XmGpuDeviceInfo;

/**
 * @brief 能力位（**回答「本构建有没有 GPU 后端」的唯一入口**）。[EVOLVING]
 * @note **稳定级取 `[EVOLVING]` 的理由**（23 篇 §3 五件套第 2 件「稳定级」）：
 *       ① **当前为何不能冻结**——能力位集合依赖未落地的后端（是否要加「设备内存可分配
 *       字节数」「支持的最大批大小」等位）尚未裁定；
 *       ② **冻结条件**——能力位集合定稿、且经单元断言钉住（含「无 GPU 构型恒报 0」这条
 *       假阳性防线）后，随 ABI 基线重生成保持不变 ⇒ 再改标 `[STABLE]`。
 */
typedef struct XmGpuCapabilities {
    uint32_t structSize;   ///< 调用方必须填 `sizeof(XmGpuCapabilities)`
    uint32_t backendMask;   ///< 后端能力位掩码（`XM_GPU_BACKEND_MASK_*`；位 i ↔ 枚举值 i）
    int32_t  deviceCount;   ///< GPU 设备数（0 = 本构型无 GPU 设备）
    uint8_t  hasGpuBackend; ///< 1 = 本构建**确实**含可用的 GPU 后端（无实现 ⇒ 恒为 0）
    uint8_t  cpuFallback;   ///< 1 = CPU 参考后端可用（**恒为 1**：它是内置路径）
    uint8_t  reserved[6];   ///< 保留；必须置 0
} XmGpuCapabilities;

/**
 * @brief 执行策略（**承诺由调用方选，不由库悄悄给默认值**）。[EVOLVING]
 * @note **稳定级取 `[EVOLVING]` 的理由**（23 篇 §3 五件套第 2 件「稳定级」）：
 *       ① **当前为何不能冻结**——策略字段集合依赖未落地的 GPU 后端（是否要加
 *       「显存池」「流优先级」等）尚未裁定；且 `batchSize` 的**合法取值范围**尚未定稿；
 *       ② **冻结条件**——策略字段集合与取值范围定稿、且经单元断言钉住后，随 ABI 基线
 *       重生成保持不变 ⇒ 再改标 `[STABLE]`。
 */
typedef struct XmGpuPolicy {
    uint32_t        structSize;   ///< 调用方必须填 `sizeof(XmGpuPolicy)`（传 NULL ⇒ 默认策略）
    int32_t         deviceIndex;  ///< 目标设备；-1 = 默认设备；>= 0 = 显式指定
    int32_t         batchSize;    ///< 批处理批大小；0 = 由实现选取；< 0 = 非法
    XmGpuDeterminism determinism; ///< 要求的确定性档（默认 `XM_GPU_DET_NONE`）
    XmGpuReduceOrder reduceOrder; ///< 要求的归约顺序（默认 `XM_GPU_REDUCE_TREE`）
    uint8_t         requireDevice;        ///< 1 = **必须**在 GPU 上执行，不允许回退
    uint8_t         requireFullPrecision; ///< 1 = 必须全精度；自检失败即失败（不回退）
    uint8_t         reserved[6];          ///< 保留；必须置 0
} XmGpuPolicy;

/**
 * @brief 精度状态（**请求的模式** vs **实际生效的模式**，17 篇 §2.4）。[EVOLVING]
 * @note **稳定级取 `[EVOLVING]` 的理由**（23 篇 §3 五件套第 2 件「稳定级」）：
 *       ① **当前为何不能冻结**——`mantissaBits` 的**口径**（是有效位数还是尾数位数）
 *       尚未裁定，且 `verified` 是否要细分「谁来验证的」尚未定；
 *       ② **冻结条件**——字段语义定稿、且经单元断言钉住后，随 ABI 基线重生成保持不变
 *       ⇒ 再改标 `[STABLE]`。
 */
typedef struct XmGpuPrecisionStatus {
    uint32_t           structSize;   ///< 调用方必须填 `sizeof(XmGpuPrecisionStatus)`
    XmGpuPrecisionMode requested;    ///< 本次请求的精度模式
    XmGpuPrecisionMode effective;    ///< **实际生效**的精度模式（查询所得，非设置所得）
    int64_t            mantissaBits; ///< 有效尾数位数（0 = 未知）
    uint8_t            verified;     ///< 1 = `effective` 来自运行时查询并已断言
    uint8_t            reserved[7];  ///< 保留；必须置 0
} XmGpuPrecisionStatus;

/**
 * @brief 结果信息（**非确定性标注的载体**；每个归约入口都返回它）。[EVOLVING]
 * @note **稳定级取 `[EVOLVING]` 的理由**（23 篇 §3 五件套第 2 件「稳定级」）：
 *       ① **当前为何不能冻结**——字段集合依赖未落地的 GPU 后端（是否要加「实际使用的
 *       设备内存字节数」「核启动耗时」等）尚未裁定；且 `cert` 字段的**判定对象**
 *       （是「数值可判定」还是「归约路径可判定」）需要随 oracle 语义定稿而澄清；
 *       ② **冻结条件**——字段集合与 `cert` 的判定对象定稿、且经单元断言钉住后，随 ABI
 *       基线重生成保持不变 ⇒ 再改标 `[STABLE]`。
 */
typedef struct XmGpuResultInfo {
    uint32_t          structSize;   ///< 调用方必须填 `sizeof(XmGpuResultInfo)`
    uint32_t          flags;        ///< 标志位（`XM_GPU_FLAG_*`）
    XmGpuBackend      backend;      ///< **实际执行**的后端（回退时 = `XM_GPU_BACKEND_CPU_REF`）
    XmGpuDeterminism  determinism;  ///< **实际达到**的确定性档（非请求档）
    int32_t           deviceIndex;  ///< 实际执行设备；回退时为 -1
    int64_t           batchCount;   ///< 实际批次数
    int64_t           elementCount; ///< 实际处理元素总数
    XmCert            cert;         ///< 可判定性（03 篇 §4）；CPU 参考后端给 BOUNDED / EXACT
    uint8_t           reserved[4];  ///< 保留；必须置 0
} XmGpuResultInfo;

/**
 * @brief GPU 上下文（**不透明句柄**：布局私有，只经 `XmGpu*` 接口访问）。[EVOLVING]
 * @note **稳定级取 `[EVOLVING]` 的理由**（23 篇 §3 五件套第 2 件「稳定级」）：
 *       ① **当前为何不能冻结**——上下文承载的**资源集合**（设备内存、流、事件）依赖
 *       未落地的 GPU 后端 ⇒ 句柄的**生命周期语义**（是否需要显式同步）还可能变；
 *       ② **冻结条件**——上下文语义定稿、且生命周期经单元断言钉住后，随 ABI 基线重生成
 *       保持不变 ⇒ 再改标 `[STABLE]`。
 */
typedef struct XmGpuContext XmGpuContext;

/* ───────────────────────────────────────────────────────────────────────────
 * 标志位（**单一命名空间**：`XmGpuResultInfo.flags` 与 `XmGpuOracleReport.flags` 共用）
 * ──────────────────────────────────────────────────────────────────────── */

/// 本结果来自**非确定性路径**（GPU 端 FMA 不可关 ⇒ D-07）
/// @note ★ **按「实际路径」置位**，不是「默认置位」：CPU 参考后端是**逐位可复现**的
///       ⇒ 给它恒置本位等于**谎报路径属性**。GPU 路径上本位**必置**。
#define XM_GPU_FLAG_NON_DETERMINISTIC 0x00000001u
/// 无 GPU 可用，已**透明回退**到 CPU 参考后端（17 篇 §4.4）
#define XM_GPU_FLAG_FALLBACK_CPU 0x00000002u
/// 实际以**降精度**模式执行（异常情况；17 篇 §4.2）
#define XM_GPU_FLAG_REDUCED_PRECISION 0x00000004u
/// 已自检：实际生效模式为**全精度**（17 篇 §4.2 第 3 步）
#define XM_GPU_FLAG_FULL_PRECISION_VERIFIED 0x00000008u
/// 已完成 CPU oracle 反查
#define XM_GPU_FLAG_CPU_ORACLE_CHECKED 0x00000010u
/// 本结果**逐位可复现**（固定结合序 + 同一构建）
#define XM_GPU_FLAG_REPRODUCIBLE 0x00000020u
/// oracle 反查：偏差在**分档阈值**内（17 篇 §4.3）
#define XM_GPU_FLAG_ORACLE_THRESHOLD_OK 0x00000040u
/// oracle 反查：**系统性偏差**检查通过（17 篇 §4.3）
#define XM_GPU_FLAG_ORACLE_BIAS_OK 0x00000080u
/// oracle 反查：与被测**同源**（同一后端）⇒ **判别力有限**
#define XM_GPU_FLAG_ORACLE_SAME_SOURCE 0x00000100u
/// oracle 反查：调用方传入的 `observed` 与本层复算值**不一致**
#define XM_GPU_FLAG_ORACLE_OBSERVED_MISMATCH 0x00000200u
/// oracle 反查：实现**自报**的误差界**确实包住**了高精度参考值
#define XM_GPU_FLAG_ORACLE_BOUND_CONSISTENT 0x00000400u

/* ───────────────────────────────────────────────────────────────────────────
 * 状态码（**横切-G 段内码**；段号 0x0FFE，段内序号只追加不复用，01 篇 §6）
 * ──────────────────────────────────────────────────────────────────────── */

/// 设备丢失 / 上下文失效（驱动级错误）
/// @note ★ **本版不可达**：本构建**无 GPU 设备、无 GPU 驱动** ⇒ 不存在驱动级错误路径
///       ⇒ 该码**只占号**（段内编号空间，删掉宏回收不了这个号），**未在任何 `@retval`
///       中登记为承诺** ⇒ 不构成「预留码写成承诺」（28 篇 D-63）。
///       待 GPU 后端落地、驱动级错误路径真正存在时，再在对应入口的 `@retval` 中登记。
#define XM_GPU_DEVICE_LOST XM_MAKE_STATUS(XM_SEG_GPU, 1)

/* ───────────────────────────────────────────────────────────────────────────
 * 设备与上下文入口
 * ──────────────────────────────────────────────────────────────────────── */

/**
 * @brief 查询**本构建**的后端能力（**运行期**能力探测，03 篇 §3.5）。[EVOLVING]
 * @param[out] out 能力信息；调用方必须先填 `out->structSize = sizeof(XmGpuCapabilities)`。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_OK         探测完成，`out` 已写入。
 * @retval XM_BAD_PARAM  `out` 为空，或 `out->structSize` 不等于 `sizeof(XmGpuCapabilities)`。
 * @note **这是「本构建有没有 GPU 后端」的唯一权威入口**：`out->hasGpuBackend`
 *       为 1 ⇒ 本构建**确实**含可用的 GPU 后端；为 0 ⇒ 没有（**本版恒为 0**）。
 * @note **编译期能力宏 `XM_HAVE_CUDA` 不等于「有 GPU 后端」**：前者是**构建开关**，
 *       后者是**运行期事实**（03 篇 §3.5：编译期宏只表达「本 TU 具备何种能力」）
 *       ⇒ **假阳性 = 不可接受**。
 * @note **稳定级取 `[EVOLVING]` 的理由**（23 篇 §3 五件套第 2 件「稳定级」）：
 *       ① **当前为何不能冻结**——本入口是**能力面**的公开契约，其字段集合与「后端存在
 *       的判定口径」尚未随 GPU 后端落地而定稿；
 *       ② **冻结条件**——能力面定稿（含「无 GPU 构型恒报 0」这条假阳性防线经单元断言
 *       钉住）后，随 ABI 基线重生成保持不变 ⇒ 再改标 `[STABLE]`。
 * @warning 本路径属于**非确定性路径族**（D-07）：能力探测本身是确定性的，但它回答的
 *          是「GPU 路径是否存在」，而 GPU 路径**不纳入** 03 篇 §6 的位级可复现承诺。
 * @see XmGpu_DeviceCount(), XmGpu_DeviceInfo()
 */
XmStatus XmGpu_Capabilities(XmGpuCapabilities* out);

/**
 * @brief 查询 GPU 设备数（**运行期**查询；无 GPU 构型下恒为 0）。[EVOLVING]
 * @param[out] count 设备数；失败时不写。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_OK         查询完成，`count` 已写入。
 * @retval XM_BAD_PARAM  `count` 为空。
 * @note 设备数为 0 **不是失败**（它是「本机构型的事实」）⇒ 归约入口据此决定是否回退。
 * @note **稳定级取 `[EVOLVING]` 的理由**（23 篇 §3 五件套第 2 件「稳定级」）：
 *       ① **当前为何不能冻结**——本入口与 `XmGpu_Capabilities().deviceCount` 的关系
 *       （是否合并为单一入口）尚未裁定；
 *       ② **冻结条件**——设备查询面定稿并经单元断言钉住后，随 ABI 基线重生成保持不变
 *       ⇒ 再改标 `[STABLE]`。
 * @warning 本路径属于**非确定性路径族**（D-07）：查询本身确定，但它描述的是 GPU 路径的
 *          存在性，而 GPU 路径**不纳入** 03 篇 §6 的位级可复现承诺。
 * @see XmGpu_Capabilities(), XmGpu_DeviceInfo()
 */
XmStatus XmGpu_DeviceCount(int32_t* count);

/**
 * @brief 查询指定 GPU 设备的信息。[EVOLVING]
 * @param[in]  deviceIndex 设备序号（须 >= 0）。
 * @param[out] out         设备信息；调用方必须先填 `out->structSize =
 *                         sizeof(XmGpuDeviceInfo)`。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_OK         设备存在，信息已写入。
 * @retval XM_BAD_PARAM  `out` 为空、`out->structSize` 不匹配，或 `deviceIndex < 0`。
 * @retval XM_UNSUPPORTED 本构型**没有**该设备（无 GPU 后端 ⇒ 恒走此路）。
 * @note **本版（无 GPU 后端）恒返回 `XM_UNSUPPORTED`**：`XM_OK` 那条路径在源码里
 *       **静态存在**（设备存在时填表返回），但在本机构型下**动态不可达**
 *       ⇒ 这是「接口为 GPU 构型预留」的事实陈述，**不是**假阳性。
 * @note **稳定级取 `[EVOLVING]` 的理由**（23 篇 §3 五件套第 2 件「稳定级」）：
 *       ① **当前为何不能冻结**——设备信息字段集合依赖未落地的 GPU 后端（是否要加驱动
 *       版本、是否要加「设备是否被独占」）尚未裁定；
 *       ② **冻结条件**——设备信息字段集合定稿、且经单元断言钉住后，随 ABI 基线重生成
 *       保持不变 ⇒ 再改标 `[STABLE]`。
 * @warning 本路径属于**非确定性路径族**（D-07）：GPU 设备的信息随驱动 / 固件版本变化，
 *          **不纳入** 03 篇 §6 的位级可复现承诺。
 * @see XmGpu_DeviceCount(), XmGpu_Capabilities()
 */
XmStatus XmGpu_DeviceInfo(int32_t deviceIndex, XmGpuDeviceInfo* out);

/**
 * @brief 创建 GPU 上下文（**显式创建 / 销毁**，禁全局隐式上下文）。[EVOLVING]
 * @param[in]  deviceIndex 目标设备；-1 = 默认设备；>= 0 = 显式指定。
 * @param[out] out         新建的上下文句柄；失败时不写。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_OK         上下文已创建（**本版创建的是 CPU 参考后端上下文**）。
 * @retval XM_BAD_PARAM  `out` 为空，或 `deviceIndex < -1`。
 * @retval XM_UNSUPPORTED 指定了某个设备，但本构型**没有**该设备。
 * @retval XM_OOM       无法分配上下文句柄（内存不足；03 篇 §5.1.1：内存不足是 FATAL 级，
 *                       与「算不动了」严格分开）⇒ **不写** `out`（句柄保持调用方的原值，
 *                       22 篇 §3.1；分配发生在写 `out` **之前**）。
 * @note **本版的行为**：`deviceIndex == -1` ⇒ 创建 **CPU 参考后端**上下文（成功）；
 *       `deviceIndex >= 0` ⇒ 本构型无设备 ⇒ `XM_UNSUPPORTED`（**不静默改成 CPU**：
 *       调用方明确点了某块卡，回退到别的后端会让「用了哪块卡」这件事不可查）。
 * @note **上下文不是线程安全的**：同一上下文不得并发提交；多线程场景各自建上下文。
 * @note **稳定级取 `[EVOLVING]` 的理由**（23 篇 §3 五件套第 2 件「稳定级」）：
 *       ① **当前为何不能冻结**——上下文承载的资源集合依赖未落地的 GPU 后端，且「创建
 *       失败是否回退」的处置口径（17 篇 §4.7）尚未裁定；
 *       ② **冻结条件**——上下文语义定稿、且生命周期经单元断言钉住后，随 ABI 基线重生成
 *       保持不变 ⇒ 再改标 `[STABLE]`。
 * @warning 本路径属于**非确定性路径族**（D-07）：GPU 上下文的创建结果依赖驱动状态，
 *          **不纳入** 03 篇 §6 的位级可复现承诺。
 * @see XmGpu_ContextDestroy(), XmGpu_PrecisionStatus()
 */
XmStatus XmGpu_ContextCreate(int32_t deviceIndex, XmGpuContext** out);

/**
 * @brief 销毁 GPU 上下文（**整体销毁**；销毁前隐式同步在途工作）。[EVOLVING]
 * @param[in] ctx 待销毁的上下文；NULL 时**无操作**（幂等）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_OK 上下文已销毁（或传入 NULL 时的空操作）。
 * @note **不得**对同一句柄重复销毁（第二次是使用后释放 ⇒ 未定义行为）。
 * @note **稳定级取 `[EVOLVING]` 的理由**（23 篇 §3 五件套第 2 件「稳定级」）：
 *       ① **当前为何不能冻结**——销毁的**同步语义**（是否需要显式的同步入口）依赖未
 *       落地的 GPU 后端 ⇒ 尚不能断言「销毁即等待在途工作完成」在本层的最终形态；
 *       ② **冻结条件**——销毁语义定稿、且经单元断言钉住后，随 ABI 基线重生成保持不变
 *       ⇒ 再改标 `[STABLE]`。
 * @warning 本路径属于**非确定性路径族**（D-07）：GPU 上下文的生命周期依赖驱动状态，
 *          **不纳入** 03 篇 §6 的位级可复现承诺。
 * @see XmGpu_ContextCreate()
 */
XmStatus XmGpu_ContextDestroy(XmGpuContext* ctx);

/**
 * @brief 查询上下文的**实际生效**精度模式（**自检的落点**，17 篇 §4.2）。[EVOLVING]
 * @param[in]  ctx 上下文句柄。
 * @param[out] out 精度状态；调用方必须先填 `out->structSize =
 *                 sizeof(XmGpuPrecisionStatus)`。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_OK         查询完成，`out` 已写入。
 * @retval XM_BAD_PARAM  `ctx` 或 `out` 为空，或 `out->structSize` 不匹配。
 * @note **查的是「实际生效」，不是「我设置了什么」**（17 篇 §4.2 第 2 步）：驱动可能
 *       在某些路径上强制降精度而不改变设置值 ⇒ 只查设置等于没查。
 * @note **本版的行为**：CPU 参考后端 ⇒ `effective == XM_GPU_PREC_FULL`、
 *       `mantissaBits == 53`、`verified == 1`（f64 的有效尾数就是 53 位）。
 * @note **稳定级取 `[EVOLVING]` 的理由**（23 篇 §3 五件套第 2 件「稳定级」）：
 *       ① **当前为何不能冻结**——GPU 后端的精度查询**机制**（驱动 API / 编译期推断）
 *       尚未落地 ⇒ `verified` 的判定口径（谁来算「已断言」）还可能变；
 *       ② **冻结条件**——精度查询机制定稿、且「查实际生效模式」经单元断言钉住后，随 ABI
 *       基线重生成保持不变 ⇒ 再改标 `[STABLE]`。
 * @warning 本路径属于**非确定性路径族**（D-07）：GPU 路径的精度模式随驱动 / 固件变化，
 *          **不纳入** 03 篇 §6 的位级可复现承诺。
 * @see XmGpu_ContextCreate()
 */
XmStatus XmGpu_PrecisionStatus(const XmGpuContext* ctx, XmGpuPrecisionStatus* out);

#ifdef __cplusplus
} /* extern "C" */
#endif

#endif /* XMATH_GPU_DEVICE_H */
