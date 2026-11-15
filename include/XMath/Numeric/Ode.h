/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Ode.h
 *  模块:   numeric（L6 数值方法） / ode（常微分方程初值问题）
 *  职责:   初值积分（**RK45 5(4)** / **DOP853 8(5,3)** 两条显式路径 +
 *          **ARK/IMEX 线性隐式型基对**一条）：PI 步长控制、嵌入对 / 步长减半
 *          误差估计、稠密输出与事件零穿越定位
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 本层给「步长减半收敛性证据」，不给认证全局界**：ODE 的全局截断
 *      误差需要解的稳定性信息（Lipshitz 常数 / 条件数），调用方一般给不出
 *      （10 篇 §4.6）⇒ `err` 只承载**可算的 E1 舍入累积上界**，全局截断误差
 *      走 `errEstimateAbs`（**估计**），`cert` 恒为 `XM_CERT_UNVERIFIED`。
 *
 *      **R2 稠密输出按需构造，不作每步默认成本**：每步多算一个插值多项式是纯
 *      浪费 ⇒ 只在用户请求插值（`XmNumeric_OdeDense`）或事件定位需要时构造。
 *      稠密输出的误差**在步内最大**（端点处等于端点值）⇒ 头注释写明「步内取值
 *      的精度劣于步端」。
 *
 *      **R3 事件检测只认「符号变化」**：切向零点（相切、不变号）**不会被发现**
 *      （10 篇 §4.6 的明确限制）⇒ 头注释必须声明；一步内多次穿越只可靠地检出
 *      奇数次 ⇒ 需要时由调用方细分步长。
 *
 *      **R4 DOP853 路径的系数有唯一可查来源**：12 级 tableau、8(5,3) 误差估计
 *      权与 7 阶稠密输出的连续延拓系数，全部取自 Hairer & Wanner 的 `dop853.f`
 *      （官方发布版）⇒ 头注释声明「哪条路径给哪种稠密输出」，避免调用方把两种
 *      形态的精度混用。
 *
 *      **R5 ARK/IMEX 路径只做「基对」，能力边界写死在正文**：本路径落地的是
 *      **线性隐式型的基对**（α = b = (1/2,1/2)、γ = 1 − 1/√2、**阶 2**、
 *      **L-稳定**）⇒ **不是** LSODA（无自动刚性切换、无 Adams/BDF 双格式）、
 *      **不是**完整的多物理场 IMEX 分裂（无字段分裂、无多右端项回调）⇒
 *      调用方**不得**按「ARK/IMEX = LSODA」理解（10 篇 §4.6.2）。
 *------------------------------------------------------------------------------
 *  依赖:   core/precision、core/status、numeric/chebyshev（取三个上界宏）
 *  导出:   XmOdeMethod、XmOdeStopReason、XmOdeRhs、XmOdeEventFn、XmOdeOptions、
 *          XmOdeResult、XmNumeric_SolveOde、XmNumeric_OdeDense、
 *          XmNumeric_OdeResultFree
 *  不变量: 成功时 result->steps > 0 且 result->rhsEvals >= 7·result->steps
 *          （**DOP853 路径更强**：>= 12·result->steps，每接受步 12 次 RHS；
 *          **ARK/IMEX 路径**：>= (2n+2)·result->steps，一次尝试 = 1 个子步 ×
 *          (2n+2) 次 RHS）；result->cert 恒为 XM_CERT_UNVERIFIED；失败时 result
 *          不被改写（唯一例外：XM_OVERFLOW 按 22 篇 §3.1 的 E1 写 result->n 的
 *          需求数）
 *  线程:   confined（一次求解内的状态在求解器对象里；不同求解互不共享）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（W6-O604：L6 数值方法层首批落地）
 *      2026-10-23  rev2  W18（D-45 ①「有界分配」）：文档化分量数上限
 *                             149 796（受约束的是 7n 个阶段导数槽 ⇒ 分配量有
 *                             可证上界 ⇒ 分配失败被限制在有界的小额申请上，
 *                             25 篇 §3）
 *      2026-10-23  rev3  W18（负责人裁定二 / 三）：规范性说明中的裸数字改写为
 *                             公共宏名（XM_NUMERIC_MAX_WORK_ELEMS，定义在
 *                             numeric/chebyshev）；并按裁定二订正 rev2 条目「分配失败
 *                             不可达」的措辞（① **不承诺**字面返回 `XM_OOM`）
 *      2026-10-24  rev4  W-K1（DOP853 落地）：`XM_ODE_DOP853` 由「本版未实现」
 *                             改为**已实现**（12 级显式 RK 8(5,3) + 7 阶稠密输出）；
 *                             声明面（导出符号名 / 结构体字段序列 / 枚举值 /
 *                             函数签名）**逐字节未变** ⇒ 零 ABI 漂移；本次只改注释
 *                             与措辞：LSODA / ARK-IMEX 仍诚实标「本版未实现」
 *      2026-10-25  rev5  W-N6a（22 篇 §3.1 出参失败契约；28 篇 D-105）：补登记
 *                             `XmNumeric_OdeDense` 的失败路径出参口径——本入口
 *                             **无独立诊断出参** ⇒ 任何失败码都不写 `y` 与 `err`
 *                             （`y` 不留半成品）。**签名与结构体布局逐字节未变**
 *                             ⇒ 零 ABI 漂移
 *      2026-10-25  rev6  W-N6e（负责人裁定「`reason` 的失败路径口径」）：把
 *                             `XmNumeric_SolveOde` 的 `@note`「失败路径也写
 *                             `reason`」**精确化**为**两类失败**——① **求解阶段
 *                             失败** ⇒ 写 `reason`；② **求解尚未开始的校验阶段
 *                             失败**（`XM_BAD_PARAM` / `XM_UNSUPPORTED` /
 *                             `XM_OVERFLOW`）⇒ **不写** `reason`（保持调用方
 *                             原值）。**不改实现**（`reason` 的写点保持现状）。
 *                             同族订正：`@param[out] result` 与盒式头「不变量」
 *                             里「失败时不写任何字段」的**过宽措辞**——`XM_OVERFLOW`
 *                             按 22 篇 §3.1 的 **E1** **必**写 `result->n` 的需求数。
 *                             **签名 / 枚举值 / 结构体布局逐字节未变** ⇒ 零 ABI 漂移
 *      2026-11-15  rev7  W-R12-ARK（ARK/IMEX 落地）：`XM_ODE_ARK_IMEX` 由「本版
 *                             未实现」改为**已实现**（线性隐式型**基对**：阶 2 /
 *                             L-稳定 / 步长减半误差估计）；`XM_ODE_LSODA` 仍**诚实**
 *                             标「本版未实现」；**刚性声明 `stiffHint = 1` 仅
 *                             ARK/IMEX 路径接受**；ARK/IMEX 另有
 *                             `n <= XM_NUMERIC_MAX_NODES` 的判红（O(n²) 工作区）。
 *                             **签名 / 枚举值 / 结构体布局逐字节未变** ⇒ 零 ABI 漂移
 *============================================================================*/
#ifndef XMATH_NUMERIC_ODE_H
#define XMATH_NUMERIC_ODE_H

#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"
#include "XMath/Numeric/Chebyshev.h"

#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/**
 * @brief ODE 积分格式（枚举即 ABI；**值一经发布不改**）。[EVOLVING]
 * @note **各值的能力边界**：`XM_ODE_DOP853` = 显式 RK 8(5,3)（12 级 + FSAL +
 *       7 阶稠密输出）✅；`XM_ODE_RK45` = 显式 RK 5(4)（Dormand–Prince，参照
 *       基线）✅；`XM_ODE_ARK_IMEX` = **成对隐式-显式（线性隐式型基对）** ✅
 *       （**阶 2**、L-稳定；**能力边界见 `XmNumeric_SolveOde` 的 `@note`**）；
 *       `XM_ODE_LSODA` = Stiff / 非 Stiff 自动切换 ⇒ **本版未实现**
 *       （恒返回 `XM_UNSUPPORTED`）。
 * @note **稳定级取 `[EVOLVING]` 的理由**（23 篇 §3 五件套第 2 件「稳定级」）：
 *       ① **当前为何不能冻结**——本枚举的值域虽已定（0…3，发布后不改），但
 *       **格式的能力边界仍在变**：`XM_ODE_LSODA` 仍**恒返回
 *       `XM_UNSUPPORTED`** ⇒ 调用方**不可**用「枚举值」推断能力；
 *       `XM_ODE_ARK_IMEX` 本版只落地**基对**（多物理场分裂、变阶**未做**）
 *       ⇒ 同一枚举值的能力边界还会再变。
 *       ② **冻结条件**——① LSODA 落地（或正式注销该枚举值）② ARK/IMEX 的
 *       多物理场分裂与变阶落地并**冻结**能力边界 ③ 届时本枚举整体可改标
 *       `[STABLE]`。
 * @note **枚举即 ABI**：新增能力只能**加值**（取未用的值），**不得**改既有值
 *       （改值 = ABI 漂移）。
 */
typedef enum XmOdeMethod {
    XM_ODE_DOP853   = 0, ///< 显式 RK 8(5,3)（12 级 + FSAL；7 阶稠密输出）✅ 已实现
    XM_ODE_LSODA    = 1, ///< Stiff / 非 Stiff 自动切换；**本版未实现**
    XM_ODE_ARK_IMEX = 2, ///< 成对隐式-显式（线性隐式型**基对**；阶 2 / L-稳定）✅ 已实现
    XM_ODE_RK45     = 3  ///< 显式 RK 5(4)（Dormand–Prince）；参照基线 ✅ 已实现
} XmOdeMethod;

/// ODE 停止原因（枚举即 ABI；值一经发布不改）
typedef enum XmOdeStopReason {
    XM_ODE_END_TIME    = 0, ///< 积分到目标时刻
    XM_ODE_EVENT       = 1, ///< 事件触发终止
    XM_ODE_MAX_STEPS   = 2, ///< 步数上限（XM_CONVERGENCE）
    XM_ODE_MIN_STEP    = 3, ///< 步长触及下限（XM_CONVERGENCE）
    XM_ODE_NONFINITE   = 4, ///< 出现非有限值（XM_NUMERIC）
    XM_ODE_SOLVER_FAIL = 5  ///< 内部求解失败（XM_NUMERIC）
} XmOdeStopReason;

/**
 * @brief 右端项回调。[STABLE]
 * @param[in]  t        当前时刻。
 * @param[in]  y        状态向量（长度 n）。
 * @param[out] dy       导数输出（长度 n）。
 * @param[in]  userData 调用方上下文（原样回传）。
 * @return XmStatus 成功返回 XM_OK。
 * @note 回调返回非 `XM_OK` ⇒ 库**立即中止并原样传播**该状态码。
 */
typedef XmStatus (*XmOdeRhs)(double t, const double* y, double* dy, void* userData);

/**
 * @brief 事件函数回调（g(t, y) 的零点即事件时刻）。[STABLE]
 * @param[in]  t        当前时刻。
 * @param[in]  y        状态向量（长度 n）。
 * @param[in]  n        分量数。
 * @param[out] g        事件函数值（**单个标量**）。
 * @param[in]  userData 调用方上下文（原样回传）。
 * @return XmStatus 成功返回 XM_OK。
 * @note 事件按**符号变化**判定 ⇒ 切向零点（不变号）不会被检出。
 */
typedef XmStatus (*XmOdeEventFn)(double t, const double* y, int64_t n, double* g, void* userData);

/**
 * @brief ODE 求解选项与问题描述（版本化结构；调用方必须填 `structSize`）。[STABLE]
 * @note 端点、初值与回调都放在本结构里：22 篇 §3 的「参数 ≤ 5 个」是必须级，
 *       而 10 篇 §2.4 的提案签名有 8 个形参 ⇒ 合并为单一版本化结构。
 *       已登记为待裁项交负责人裁定。
 */
typedef struct XmOdeOptions {
    uint32_t      structSize; ///< 调用方必须填 sizeof(XmOdeOptions)
    XmOdeRhs      rhs;        ///< 右端项回调；不可为 NULL
    void*         rhsData;    ///< 右端项上下文（原样回传）
    XmOdeEventFn  event;      ///< 事件函数；可为 NULL（不检测事件）
    void*         eventData;  ///< 事件函数上下文（原样回传）
    const double* y0;         ///< 初值向量（长度 n）；不可为 NULL
    double        t0;         ///< 起始时刻
    double        tEnd;       ///< 终止时刻（须与 t0 不同）
    double        rtol;       ///< 相对容差；> 0
    double        atol;       ///< 绝对容差；> 0
    double        minStep;    ///< 最小步长；> 0（触及 ⇒ XM_CONVERGENCE）
    int64_t       n;          ///< 解分量数；> 0；**上限 XM_NUMERIC_MAX_WORK_ELEMS / 7**（超出 ⇒ XM_BAD_PARAM）
    int64_t       maxSteps;   ///< 最大步数；> 0（超限 ⇒ XM_CONVERGENCE）
    uint8_t       method;     ///< XmOdeMethod；取值须落在枚举内
    uint8_t       stiffHint;  ///< 1 = 调用方声明刚性（**仅 XM_ODE_ARK_IMEX 接受**；
                                ///< 显式非刚性格式（RK45 / DOP853）据此返回
                                ///< XM_UNSUPPORTED；ARK/IMEX 路径**只作声明**，
                                ///< 不改变算法）
    uint8_t       reserved[6];///< 保留；调用方必须置 0
} XmOdeOptions;

/**
 * @brief ODE 求解结果（版本化结构；调用方必须填 `structSize`）。[STABLE]
 */
typedef struct XmOdeResult {
    uint32_t        structSize;    ///< 调用方必须填 sizeof(XmOdeResult)
    double*         y;             ///< 解缓冲（**调用方提供**；长度 n）
    int64_t         yCap;          ///< y 的容量（元素个数）；< n ⇒ XM_OVERFLOW
    int64_t         n;             ///< 解分量数
    XmErrBound      err;           ///< 误差**上界**：只含 E1 舍入累积部分
    double          errEstimateAbs;///< 全局截断误差**估计**（**非上界**）
    double          tEnd;          ///< 终止时刻
    double          eventTime;     ///< 事件时刻（未触发事件时为 NaN）
    int64_t         steps;         ///< 接受步数
    int64_t         rejected;      ///< 拒步数
    int64_t         rhsEvals;      ///< 右端项求值次数
    XmOdeStopReason reason;        ///< 停止原因
    XmCert          cert;          ///< 恒为 XM_CERT_UNVERIFIED（全局误差不可认证）
    void*           dense;         ///< 稠密输出状态（**库分配**；须经
                                    ///< XmNumeric_OdeResultFree 释放）
    uint8_t         reserved[4];   ///< 保留；调用方必须置 0
} XmOdeResult;

/**
 * @brief 求解常微分方程初值问题。[STABLE]
 * @param[in]  opt    选项与问题描述；不可为 NULL。
 * @param[out] result 结果；失败时**不写任何字段**（唯一例外：`XM_OVERFLOW`
 *                按 22 篇 §3.1 的 **E1** 写入 `result->n` 的需求数）。
 * @param[out] reason 停止原因（**诊断出参**：成功与**求解阶段失败**都写；
 *                  **求解未开始的校验阶段失败不写**，保持调用方原值——
 *                  判定口径见下 `@note`）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM opt / result 为空；structSize 不匹配；n <= 0；
 *                容差非正；maxSteps <= 0；minStep <= 0；t0 == tEnd；y0 为空；
 *                **n > XM_NUMERIC_MAX_WORK_ELEMS / 7**（该上界随该宏联动，
 *                故此处**不写派生裸值** ⇒ 宏一改，注释不会静默变陈旧）；
 *                **格式为 XM_ODE_ARK_IMEX 且 n > XM_NUMERIC_MAX_NODES**
 *                （该路径的工作区是 O(n²) ⇒ 另有上界，见下方 @note）。
 * @retval XM_OVERFLOW result->y 为空或 result->yCap < n（此时写入 result->n
 *                = 所需元素数，调用方扩容后重试）。
 * @retval XM_UNSUPPORTED 请求的格式本版未实现（**XM_ODE_LSODA**），或
 *                **stiffHint = 1 且格式不是 XM_ODE_ARK_IMEX**（显式非刚性格式
 *                不接受刚性声明）。
 * @retval XM_CONVERGENCE 步数上限耗尽，或步长触及 minStep 下限。
 * @retval XM_NUMERIC 右端项或事件函数产生非有限值，或回调返回非 XM_OK
 *                （该状态码**原样传播**）。
 * @note **分量数上限是「分配失败必须被处理」的落点**：上界让分配量有**可证上界**
 *       ⇒ 超出上界在**分配之前**就被判红（`XM_BAD_PARAM`）⇒ 分配失败被限制在
 *       **有界的小额申请**上（25 篇 §3；28 篇 D-45 ①「有界分配」；⚠ 裁定二：①
 *       **不承诺**字面返回 `XM_OOM`）。上限 = XM_NUMERIC_MAX_WORK_ELEMS / 7
 *       （受约束的是 7n 这个**元素数**，不是 n 本身；⚠ 此处**不写派生裸值**
 *       ⇒ 宏一改，注释不会静默变陈旧）。
 * @note ⚠ **三条路径的层内工作区不同**（`<= XM_NUMERIC_MAX_WORK_ELEMS / 7`
 *       是**共用的判红门槛**）：RK45 路径是 **7n** 个阶段导数槽（加 6 块 n 元
 *       缓冲）；DOP853 路径是 **12n** 个阶段导数槽（加 13n 的状态/导数/稠密输出
 *       系数块，另有稠密输出状态自身的 9n 与构造时的 4n 暂存）⇒ DOP853 路径的
 *       实际分配量是该门槛的**有界倍数**（仍为可证上界 ⇒ 分配失败仍被限制在
 *       有界申请上）；**ARK/IMEX 路径的工作区是 O(n²)**（矩阵 (I − hγJ) 就地 LU
 *       + 若干 n 元缓冲）⇒ **另有 n <= XM_NUMERIC_MAX_NODES 的判红**
 *       （28 篇 D-45 ①「有界分配」：上界先判红 ⇒ 分配量有可证上界）。
 *       ⚠ 稠密输出状态的 9n = 8 个连续延拓系数块 + **1 块求值工作区**
 *       （22 篇 §3.1：求值先写工作区、全部算完才提交 ⇒ 失败不写调用方出参）。
 * @note **DOP853 的误差估计口径**（03 篇 §8 范式 7：归约类算法必须声明口径）：
 *       逐分量混合容差 `sc_i = atol + rtol·max(|y_i^起点|, |y_i^终点|)`；
 *       误差估计 `Δ_i = y₈,i − y₅,i`（5 阶嵌入对；**估计**，**非上界**）；
 *       归约取**逐分量混合容差的最大值**（∞-范数）`max_i |Δ_i| / sc_i`。
 *       步长控制的阶标度随之取 1/(p+1) = 1/6（p = 嵌入解阶 5；误差估计的
 *       局部阶实测为 6）。
 * @note **`err` 只含 E1 舍入量**（各步局部舍入上界的累加，**不含**误差沿解的
 *       传播放大 ⇒ 严格意义上**不是**全局误差上界）；全局截断误差在
 *       `errEstimateAbs`（**估计**），`cert` 恒为 `XM_CERT_UNVERIFIED`
 *       （盒式头 R1）。传播放大需要解的 Lipschitz 信息，调用方一般给不出
 *       ⇒ 本层不宣称全局误差界。
 * @note **有效上界取宽松者**：按 03 篇 §3.1 的 D-22 裁定，用
 *       `max(err.abs, err.rel·|value|)` 判「误差是否落在界内」。
 * @note **ARK/IMEX 路径（XM_ODE_ARK_IMEX）的格式与口径**：
 *       ① **格式**（线性隐式型基对；系数取自层内的 `ArkImexCoeffs.inc`，由
 *       `GenArkImexCoeffs.py` 生成 ⇒ **禁手抄**）：
 *       `(I − h·γ·J)·k_i = f(t_n + α_i·h, y_n + h·Σ_j a_ij·k_j)`、
 *       `y_{n+1} = y_n + h·Σ_i b_i·k_i`，其中 γ = 1 − 1/√2、α = b = (1/2,1/2)、
 *       J = ∂f/∂y 在**步首**的值（层内中心差分）⇒ **阶 2**、**L-稳定**
 *       （R(∞) = 0）；A 严格下三角 ⇒ **无 Newton 迭代**。
 *       ② **误差估计**：取**嵌入对**（用第一级的 k₁ 组成一阶嵌入解
 *       ŷ = y_n + h·k₁）⇒ Δ = 2 阶解 − 一阶嵌入解 是 **O(h²)** 的量（**估计**、
 *       **非上界**）⇒ **与方法的全局误差（O(h²)）同阶** ⇒ 步长控制的阶标度取
 *       **1/2** ⇒ 容差语义与 RK45 / DOP853 路径一致（rtol ⇒ 全局误差 ~ rtol）；
 *       全局截断误差仍走 `errEstimateAbs`（**估计**），`cert` 恒为
 *       `XM_CERT_UNVERIFIED`。
 *       ③ **稠密输出**：三次 Hermite（与 RK45 路径同形态）⇒ 步内插值误差
 *       O(h⁴)，但端点值本身只有 2 阶精度 ⇒ **稠密输出整体不超过 2 阶**。
 *       ④ **Jacobian 是步首的中心差分近似**（非解析导数）⇒ 对刚性问题是
 *       **相对精度地板** ≈ |λ|·T·√u（u = 单位舍入）⇒ 需要精确 Jacobian 的场景
 *       **不可**直接用本路径。
 * @note **ARK/IMEX 路径的能力边界（不得冒称）**：① **不是 LSODA**（无自动
 *       刚性切换、无 Adams/BDF 双格式）；② **不是完整的多物理场 IMEX 分裂**
 *       （无字段分裂、无多右端项回调、无逐场误差控制）；③ **无变阶**（基对的
 *       阶固定为 2）；④ `stiffHint` 在本路径**只作声明**，不改变算法（路径
 *       恒为隐式线性化）；⑤ **Jacobian 是步首的中心差分近似**（非解析导数）
 *       ⇒ 需要精确 Jacobian 的场景不可直接使用本路径。
 * @note 事件按**符号变化**判定 ⇒ 切向零点不被检出（盒式头 R3）。
 * @note **`reason` 的失败路径口径（22 篇 §3.1 的 E2 具名例外）**：本出参的语义
 *       是「**ODE 停止原因**」⇒ 判据是**阶段**，不是状态码本身：
 *       ① **求解阶段失败 ⇒ 写 `reason`**：ODE **已经开跑**、因而存在「停止原因」
 *          ⇒ 写入对应的 `XmOdeStopReason`——步数上限 `XM_ODE_MAX_STEPS`、
 *          步长下限 `XM_ODE_MIN_STEP`（二者对应 `XM_CONVERGENCE`）、非有限值
 *          `XM_ODE_NONFINITE`（对应 `XM_NUMERIC`）、求解器内部失败
 *          `XM_ODE_SOLVER_FAIL`（含右端项 / 事件回调返回非 `XM_OK`——该状态码
 *          **原样传播**，但停止原因记 `XM_ODE_SOLVER_FAIL`）。
 *       ② **求解尚未开始的校验阶段失败 ⇒ 不写 `reason`**（保持调用方原值）：
 *          `XM_BAD_PARAM`（空指针 / `structSize` 不匹配 / `n <= 0` / 容差非正 /
 *          `maxSteps <= 0` / `minStep <= 0` / `t0 == tEnd` / `y0` 含 NaN /
 *          `n` 超上限）与 `XM_UNSUPPORTED`（格式未实现 / `stiffHint != 0`）
 *          ——此时 ODE **从未开始求解** ⇒ **不存在**「停止原因」⇒ 不写是
 *          **语义正确**的，不是漏写。
 *       ⚠ `XM_OVERFLOW`（`result->y` 为空或 `yCap < n`）同属第 ② 类：**只**写
 *          `result->n` 的需求数（22 篇 §3.1 的 **E1**），**不写** `reason`。
 *       ⚠ **同一个状态码可能落在两类里**：`XM_BAD_PARAM` 既可能是第 ② 类的
 *          入参校验失败（**不写** `reason`），也可能是第 ① 类里右端项 / 事件
 *          回调返回的失败码（**原样传播**、**写** `XM_ODE_SOLVER_FAIL`）
 *          ⇒ 调用方判「`reason` 是否被写」必须**先看阶段**，不能只看状态码。
 *       ⇒ 与 **E2** 的三条件一致：① `reason` 是本入口**唯一**的诊断出参；
 *         ② 本 `@param[out]` 与本 `@note` **显式写明**何时写；③ 凡「存在停止
 *         原因」的失败**必写**（不留空）——**没有**停止原因可写时按 22 篇 §3.1
 *         的通则**不写**。
 * @note 复用同一个 result 结构前须先调 `XmNumeric_OdeResultFree`（释放稠密
 *       输出状态），否则旧状态泄漏。
 * @see XmNumeric_OdeDense, XmNumeric_OdeResultFree
 */
XmStatus XmNumeric_SolveOde(const XmOdeOptions* opt, XmOdeResult* result, XmOdeStopReason* reason);

/**
 * @brief 稠密输出：取步内任意时刻的解。[STABLE]
 * @param[in]  r    求解结果（须含稠密输出状态；即刚完成的求解）。
 * @param[in]  t    求值时刻（须落在**最后一步**的时间跨度内）。
 * @param[out] y    解输出（**调用方提供**；长度 r->n）；**失败时不写**
 *                  （22 篇 §3.1 的通则：失败后每个元素逐位等于调用方原值）。
 * @param[out] err  误差上界；成功时恒被写入，失败时不写。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM r / y / err 为空，或 r->n <= 0。
 * @retval XM_INVALID_STATE 结果对象的稠密输出状态（`dense`）为空，无可插值状态。
 * @retval XM_DOMAIN    t 不在最后一步的时间跨度内。
 * @retval XM_NUMERIC   插值过程中出现非有限值。
 * @note **失败路径的出参口径（22 篇 §3.1）**：本入口**没有**独立诊断出参 ⇒
 *       **任何失败码都不写任何出参**——`y` 与 `err` 都保持调用方原值（`y` 不留
 *       半成品）。实现口径是「层内工作区算完 → 最后一次性提交」。
 * @note **稠密输出的形态由求解格式决定**：① `XM_ODE_RK45` ⇒ **三次 Hermite**
 *       插值（端点值 + 端点导数），插值误差 O(h⁴)；② `XM_ODE_DOP853` ⇒
 *       **7 阶连续延拓**（连续延拓系数表取自 Hairer & Wanner 的 `dop853.f`），
 *       步内插值误差 O(h⁸)。两者的**端点处插值值恒等于端点值** ⇒ **步内取值的
 *       精度劣于步端**（盒式头 R2）。
 * @note `err` 只含**插值运算的 E1 舍入上界**；插值本身的截断误差属 E4 离散化，
 *       **不可认证** ⇒ 本接口不宣称误差界（`cert` 恒 UNVERIFIED）。
 * @see XmNumeric_SolveOde
 */
XmStatus XmNumeric_OdeDense(const XmOdeResult* r, double t, double* y, XmErrBound* err);

/**
 * @brief 释放求解结果持有的库内资源（稠密输出状态）。[STABLE]
 * @param[in,out] result 目标结果；NULL 时无操作。
 * @note 释放后 `result->dense` 置 NULL；其余字段**保持不变**（不写结果语义）。
 * @note 重复调用安全（第二次是空操作）。
 * @see XmNumeric_SolveOde
 */
void XmNumeric_OdeResultFree(XmOdeResult* result);

#ifdef __cplusplus
} /* extern "C" */
#endif

#endif /* XMATH_NUMERIC_ODE_H */
