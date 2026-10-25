/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Verify.h
 *  模块:   gpu（横切-G GPU 加速） / verify（CPU oracle 反查）
 *  职责:   用独立 CPU 参考实现反查归约结果，给出偏差统计与门禁判定
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 GPU 路径的正确性不能自证**（17 篇 §1.4）：GPU 端后端默认不做正确舍入
 *      ⇒ 其自报的"误差"不构成上界 ⇒ 只能用**独立的 CPU 参考实现**反查。
 *      ⇒ 本入口**不复用**被测核的代码路径做参考：参考实现住在 `src/Gpu/Oracle.cpp`，
 *      与被测核（`src/Gpu/Reduce.cpp`）**结构上分离**。
 *
 *      **R2 同源时必须如实说「判别力有限」**（本波诚实性底座）：本机构型**没有 GPU**
 *      ⇒ 被测侧与 oracle 侧**跑在同一后端**（CPU 参考后端）⇒ 这时的反查是**同源自证**，
 *      **不构成跨后端验证** ⇒ 报告里 `sameSource` **必须**为 1，标志位
 *      `XM_GPU_FLAG_ORACLE_SAME_SOURCE` **必须**置位 ⇒ **不得**让读者误以为
 *      跨后端验证已成立。
 *
 *      **R3 反查要回答三个问题**：① 偏差多大（绝对 / 相对）；② 是否超阈（按规模分档，
 *      17 篇 §4.3）；③ 有没有**系统性偏差**（`|mean(rel)| ≤ 4·std/sqrt(N)`，
 *      17 篇 §4.3）⇒ "GPU 比 CPU 系统性地偏大"是**实现缺陷**，不是舍入。
 *------------------------------------------------------------------------------
 *  依赖:   gpu/device（XmGpuPolicy、XmGpuResultInfo）、gpu/reduce（XmGpuReduceKind）、
 *          core/precision（XmErrBound、XmCert）、core/status（XmStatus）
 *  导出:   XmGpuOracleInput、XmGpuOracleReport、XmGpu_OracleCheck
 *  不变量: ① 成功路径上 `out` **全写**；失败路径上**不写**（22 篇 §3.1）；
 *          ② 本机构型（无 GPU）下 `out->sameSource == 1` 且
 *             `XM_GPU_FLAG_ORACLE_SAME_SOURCE` 置位（**同源 ⇒ 判别力有限**）；
 *          ③ `out->withinThreshold == 1` ⇒ 偏差在**分档阈值**内（17 篇 §4.3）
 *  线程:   immutable（纯函数，无状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-25  rev1  初版（W-GPU：横切-G CPU oracle 反查首批；**公共头先行**）
 *============================================================================*/
#ifndef XMATH_GPU_VERIFY_H
#define XMATH_GPU_VERIFY_H

#include "XMath/Gpu/Device.h"
#include "XMath/Gpu/Reduce.h"

#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"

#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/**
 * @brief oracle 反查的输入（**版本化**；调用方必须填 `structSize`）。[EVOLVING]
 * @note **稳定级取 `[EVOLVING]` 的理由**（23 篇 §3 五件套第 2 件「稳定级」）：
 *       ① **当前为何不能冻结**——反查的**输入面**（是否要支持「同时反查多批」「传入
 *       调用方的实测值逐位比对」）尚未裁定；
 *       ② **冻结条件**——输入面定稿、且经单元断言钉住后，随 ABI 基线重生成保持不变
 *       ⇒ 再改标 `[STABLE]`。
 */
typedef struct XmGpuOracleInput {
    uint32_t        structSize;      ///< 调用方必须填 `sizeof(XmGpuOracleInput)`
    XmGpuReduceKind kind;            ///< 被反查的归约族
    const double*   values;          ///< 输入缓冲（`count` 个 f64）
    int64_t         count;           ///< 输入元素个数（须 >= 0）
    const double*   observed;        ///< 被反查的实测值（可空 = 由本层用被测路径复算一次）
    int32_t         biasSampleCount; ///< 系统性偏差检查的样本数（<= 0 = 不做该子检查）
    int32_t         biasSampleLength;///< 每个偏差样本的长度（须 >= 1）
    uint8_t         reserved[8];     ///< 保留；必须置 0
} XmGpuOracleInput;

/**
 * @brief oracle 反查报告（**偏差统计 + 门禁判定 + 同源标注**）。[EVOLVING]
 * @note **稳定级取 `[EVOLVING]` 的理由**（23 篇 §3 五件套第 2 件「稳定级」）：
 *       ① **当前为何不能冻结**——报告字段集合（是否要补「分位数」「逐样本明细」）尚未
 *       裁定；且「同源」的判定口径（后端相同即同源，还是「同源 + 同算法」才算同源）
 *       需要随 GPU 后端落地而澄清；
 *       ② **冻结条件**——报告字段集合与同源判定口径定稿、且经单元断言钉住后，随 ABI
 *       基线重生成保持不变 ⇒ 再改标 `[STABLE]`。
 */
typedef struct XmGpuOracleReport {
    uint32_t structSize;             ///< 调用方必须填 `sizeof(XmGpuOracleReport)`
    uint32_t flags;                  ///< 标志位（`XM_GPU_FLAG_*`）
    int64_t  sampleCount;            ///< 参与系统性偏差统计的样本数（0 = 未做该子检查）
    double   maxAbsDeviation;        ///< 与独立参考实现的最大**绝对**偏差
    double   maxRelDeviation;        ///< 与独立参考实现的最大**相对**偏差
    double   meanRelDeviation;       ///< 偏差子检查的相对偏差均值
    double   relStdDeviation;        ///< 偏差子检查的相对偏差标准差（样本标准差，N−1）
    double   thresholdAbs;           ///< 本次按规模分档的**绝对**阈值（17 篇 §4.3）
    uint8_t  withinThreshold;        ///< 1 = 偏差在分档阈值内
    uint8_t  biasWithinThreshold;    ///< 1 = 系统性偏差子检查通过（或未做 ⇒ 置 1）
    uint8_t  sameSource;             ///< 1 = oracle 与被测**同源** ⇒ **判别力有限**
    uint8_t  observedMismatch;       ///< 1 = 调用方给的 `observed` 与本层复算值不一致
    uint8_t  boundConsistent;        ///< 1 = 实现**自报**的误差界确实包住了高精度参考值
    uint8_t  reserved[3];            ///< 保留；必须置 0
} XmGpuOracleReport;

/**
 * @brief 用**独立的 CPU 参考实现**反查一次归约结果。[EVOLVING]
 * @param[in]  policy 执行策略（NULL ⇒ 默认策略）；它同时决定被测侧的**归约顺序**。
 * @param[in]  in     反查输入（版本化；`in->structSize` 须等于 `sizeof(XmGpuOracleInput)`）。
 * @param[out] out    反查报告（版本化；`out->structSize` 须等于 `sizeof(XmGpuOracleReport)`）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_OK         反查完成；`out` 已写入。
 * @retval XM_BAD_PARAM  出参为空、`structSize` 不匹配、归约族未登记、`count < 0`、
 *                       `count > 0` 但 `values` 为空、策略字段非法，或输入中含 NaN。
 * @retval XM_DOMAIN    输入中含 ±Inf，或 `kind == XM_GPU_REDUCE_KIND_MEAN` 且
 *                       `count == 0`（空集的均值**未定义**）。
 * @retval XM_NUMERIC   运算中产生 ±Inf（上溢）⇒ 被测值不可信。
 * @retval XM_UNSUPPORTED `policy->requireDevice == 1` 但本构型没有 GPU 设备。
 * @note **反查做三件事**：① 用**独立参考实现**（同一结合序、不同代码路径）复算 ⇒
 *       得最大绝对 / 相对偏差；② 按**规模分档**判定是否超阈（`n ≤ 1e3` ⇒ 8 ULP；
 *       `n > 1e3` ⇒ `4·log2(n)·u`，`u = 2⁻⁵³`；17 篇 §4.3）；③ 在若干**互不重叠的
 *       等长块**上做**系统性偏差**检查（`|mean(rel)| ≤ 4·std/sqrt(N)`）。
 * @note ★ **同源 ⇒ 判别力有限（不可省略的诚实标注）**：本机构型**没有 GPU** ⇒ 被测侧
 *       与 oracle 侧**同后端** ⇒ 报告里 `sameSource` **必为 1**、
 *       `XM_GPU_FLAG_ORACLE_SAME_SOURCE` **必置位** ⇒ **本结果不构成跨后端验证**。
 *       只有在**存在真实 GPU 后端**且反查在**异构后端**上完成时，这条限制才解除。
 * @note **误差界自洽性**：`boundConsistent` 回答「实现**自报**的误差界是不是真的
 *       上界」——把被测值与**高精度参考值**（补偿求和）比，检查偏差是否落在
 *       「被测界 + 参考界」之内（03 篇 §3.1：误差界是**上界**，不是估计值）。
 * @note **稳定级取 `[EVOLVING]` 的理由**（23 篇 §3 五件套第 2 件「稳定级」）：
 *       ① **当前为何不能冻结**——分档阈值里的常数 `C = 4` 是**工程估算**（17 篇 §4.3
 *       明写「登记为可推翻项」）⇒ 阈值口径在被实测推翻前**不能冻结**；
 *       ② **冻结条件**——分档常数经实测校准（并把校准过程写进 17 篇）后，随 ABI 基线
 *       重生成保持不变 ⇒ 再改标 `[STABLE]`。
 * @warning 本路径属于**非确定性路径族**（D-07）：反查的结论**只在被测侧同属 GPU
 *          路径时**才覆盖 GPU 语义，而 GPU 路径**不纳入** 03 篇 §6 的位级可复现承诺。
 * @see XmGpu_ReduceSum(), XmGpu_Capabilities()
 */
XmStatus XmGpu_OracleCheck(const XmGpuPolicy* policy, const XmGpuOracleInput* in,
                            XmGpuOracleReport* out);

#ifdef __cplusplus
} /* extern "C" */
#endif

#endif /* XMATH_GPU_VERIFY_H */
